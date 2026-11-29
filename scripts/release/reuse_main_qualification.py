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

Fetch = Callable[[str], dict]


def github_fetch(token: str) -> Fetch:
    def fetch(path: str) -> dict:
        request = urllib.request.Request(
            f"https://api.github.com/{path}",
            headers={
                "Accept": "application/vnd.github+json",
                "Authorization": f"Bearer {token}",
                "X-GitHub-Api-Version": "2022-11-28",
            },
        )
        with urllib.request.urlopen(request, timeout=30) as response:
            return json.load(response)

    return fetch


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
) -> tuple[bool, list[str]]:
    deadline = clock() + wait_seconds
    pending = list(workflows)
    notes: list[str] = []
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
