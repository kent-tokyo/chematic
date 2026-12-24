#!/usr/bin/env python3
"""Decide whether a release tag can reuse main's qualification runs.

A release tag must name a commit on ``main`` (``check_release_tag.py``), and
every push to ``main`` already runs CI, Coverage and Security for that commit
with the same ``push`` event semantics the Release workflow uses when it calls
those workflows. Running them a second time for the tag doubled the runner load
right after each release merge and added about 55 minutes to every release.

This script looks up the ``push`` runs of each qualification workflow on
``main`` for the tagged commit. When a run is still queued or in progress it
waits for it. It prints ``reused=true`` only when every workflow has a
successful run for exactly that commit; otherwise (no run, a failed or
cancelled run, or the wait timed out) it prints ``reused=false`` and the
Release workflow runs the full qualification itself, as before.

One exception: GitHub's macOS pool sometimes cancels a job that no runner ever
picked up. A run whose only non-passing jobs are of that kind tested nothing
that failed, so its failed jobs are re-run (up to ``MAX_RERUNS`` times) and
waited for. The rule matches ``.github/workflows/ci-status.yml``.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
import urllib.request
from typing import Callable, Iterable

ACTIVE = {"queued", "in_progress", "waiting", "requested", "pending"}
DEFAULT_WORKFLOWS = ("ci.yml", "coverage.yml", "security.yml")
PASSING = {"success", "skipped", "neutral"}
MAX_RERUNS = 3

Fetch = Callable[[str], dict]
Rerun = Callable[[str], None]


def _request(token: str, path: str, method: str = "GET") -> urllib.request.Request:
    return urllib.request.Request(
        f"https://api.github.com/{path}",
        method=method,
        headers={
            "Accept": "application/vnd.github+json",
            "Authorization": f"Bearer {token}",
            "X-GitHub-Api-Version": "2022-11-28",
        },
    )


def github_fetch(token: str) -> Fetch:
    def fetch(path: str) -> dict:
        with urllib.request.urlopen(_request(token, path), timeout=30) as response:
            return json.load(response)

    return fetch


def github_rerun(token: str) -> Rerun:
    def rerun(path: str) -> None:
        with urllib.request.urlopen(_request(token, path, "POST"), timeout=30):
            pass

    return rerun


def only_never_started(jobs: Iterable[dict]) -> bool:
    """True when every non-passing job was cancelled before a runner took it."""
    bad = [job for job in jobs if job.get("conclusion") not in PASSING]
    return bool(bad) and all(
        job.get("conclusion") == "cancelled"
        and not job.get("runner_name")
        and not job.get("steps")
        for job in bad
    )


def classify(runs: Iterable[dict], sha: str, workflow: str) -> tuple[str, dict | None]:
    """Return ("success" | "active" | "unusable", run) for one workflow."""
    matching = [
        run
        for run in runs
        if run.get("head_sha") == sha
        and run.get("event") == "push"
        and run.get("head_branch") == "main"
        and str(run.get("path", "")).endswith(f".github/workflows/{workflow}")
    ]
    for run in matching:
        if run.get("status") == "completed" and run.get("conclusion") == "success":
            return "success", run
    for run in matching:
        if run.get("status") in ACTIVE:
            return "active", run
    return "unusable", (matching[0] if matching else None)


def decide(
    fetch: Fetch,
    repo: str,
    sha: str,
    workflows: Iterable[str],
    wait_seconds: float,
    poll_seconds: float,
    sleep: Callable[[float], None] = time.sleep,
    clock: Callable[[], float] = time.monotonic,
    rerun: Rerun | None = None,
) -> tuple[bool, list[str]]:
    deadline = clock() + wait_seconds
    pending = list(workflows)
    notes: list[str] = []
    # workflow -> (number of re-runs requested, run_attempt last re-run)
    reruns: dict[str, tuple[int, int]] = {}
    while True:
        still_active: list[str] = []
        for workflow in pending:
            data = fetch(
                f"repos/{repo}/actions/workflows/{workflow}/runs"
                f"?head_sha={sha}&event=push&branch=main&per_page=20"
            )
            state, run = classify(data.get("workflow_runs", []), sha, workflow)
            if state == "success":
                notes.append(f"{workflow}: reused {run['html_url']}")
            elif state == "active":
                still_active.append(workflow)
            elif rerun is not None and run is not None and run.get("status") == "completed":
                count, last = reruns.get(workflow, (0, 0))
                attempt = run.get("run_attempt", 1)
                if attempt <= last:
                    # The API still shows the attempt that was just re-run.
                    still_active.append(workflow)
                    continue
                jobs = fetch(f"repos/{repo}/actions/runs/{run['id']}/jobs?filter=latest&per_page=100")
                if count >= MAX_RERUNS or not only_never_started(jobs.get("jobs", [])):
                    notes.append(f"{workflow}: not reusable ({run.get('conclusion')} {run.get('html_url')})")
                    return False, notes
                rerun(f"repos/{repo}/actions/runs/{run['id']}/rerun-failed-jobs")
                reruns[workflow] = (count + 1, attempt)
                notes.append(f"{workflow}: re-ran jobs that never got a runner ({count + 1}/{MAX_RERUNS})")
                still_active.append(workflow)
            else:
                detail = (
                    f"{run.get('status')}/{run.get('conclusion')} {run.get('html_url')}"
                    if run
                    else "no push run on main for this commit"
                )
                notes.append(f"{workflow}: not reusable ({detail})")
                return False, notes
        if not still_active:
            return True, notes
        if clock() >= deadline:
            notes.append(f"timed out waiting for {', '.join(still_active)}")
            return False, notes
        pending = still_active
        sleep(poll_seconds)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", default=os.environ.get("GITHUB_REPOSITORY"))
    parser.add_argument("--sha", default=os.environ.get("GITHUB_SHA"))
    parser.add_argument("--workflow", action="append", dest="workflows")
    parser.add_argument("--wait-minutes", type=float, default=120)
    parser.add_argument("--poll-seconds", type=float, default=60)
    args = parser.parse_args()
    token = os.environ.get("GH_TOKEN") or os.environ.get("GITHUB_TOKEN")
    if not (args.repo and args.sha and token):
        print("repo, sha and GH_TOKEN are required", file=sys.stderr)
        return 2
    try:
        reused, notes = decide(
            github_fetch(token),
            args.repo,
            args.sha,
            args.workflows or DEFAULT_WORKFLOWS,
            args.wait_minutes * 60,
            args.poll_seconds,
            rerun=github_rerun(token),
        )
    except Exception as error:  # an API failure falls back to full qualification
        reused, notes = False, [f"lookup failed: {error}"]
    for note in notes:
        print(note)
    result = f"reused={'true' if reused else 'false'}"
    print(result)
    if os.environ.get("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as out:
            out.write(result + "\n")
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as out:
            out.write("### Release qualification\n\n")
            out.write("".join(f"- {note}\n" for note in notes))
            out.write(f"\n`{result}`\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
