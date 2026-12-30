#!/usr/bin/env python3
"""Pack and test the MCP Bundle (``.mcpb``) of chematic-mcp.

``pack`` puts one prebuilt server per operating system, the licenses and
``crates/chematic-mcp/mcpb/manifest.json`` into one archive. It adds the
version and the tool list, which it asks the Linux server for, so it runs on
Linux x86-64. ``smoke`` starts a server the way an MCP client does and calls a
few tools; it takes the bundle or a single binary.
"""

from __future__ import annotations

import argparse
import json
import struct
import subprocess
import sys
import tempfile
import tomllib
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "crates/chematic-mcp/mcpb/manifest.json"
LICENSES = ROOT / "crates/chematic-py/licenses"
SERVERS = {
    "darwin": "server/darwin/chematic-mcp",
    "win32": "server/win32/chematic-mcp.exe",
    "linux": "server/linux/chematic-mcp",
}
CPU_X86_64, CPU_ARM64 = 0x01000007, 0x0100000C
ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
ASPIRIN_INCHI = "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)"


class BundleError(RuntimeError):
    pass


def workspace_version() -> str:
    return tomllib.loads((ROOT / "Cargo.toml").read_text(encoding="utf-8"))["workspace"]["package"]["version"]


def check_binary(platform: str, data: bytes) -> None:
    """Refuse a binary that would not start on a user's computer."""
    if platform == "darwin":
        if data[:4] != b"\xca\xfe\xba\xbe":
            raise BundleError("the macOS server is not a universal binary")
        count = struct.unpack(">I", data[4:8])[0]
        cpus = {struct.unpack(">I", data[8 + 20 * i : 12 + 20 * i])[0] for i in range(count)}
        if cpus != {CPU_X86_64, CPU_ARM64}:
            raise BundleError("the macOS server must hold x86_64 and arm64")
    elif platform == "win32":
        if data[:2] != b"MZ":
            raise BundleError("the Windows server is not an .exe file")
        if b"vcruntime140" in data.lower():
            raise BundleError("the Windows server needs the Visual C++ runtime; build it with +crt-static")
    else:
        if data[:5] != b"\x7fELF\x02" or struct.unpack("<H", data[18:20])[0] != 62:
            raise BundleError("the Linux server is not an x86-64 ELF file")
        offset = struct.unpack("<Q", data[32:40])[0]
        size, count = struct.unpack("<HH", data[54:58])
        types = {struct.unpack("<I", data[offset + size * i :][:4])[0] for i in range(count)}
        if 3 in types:  # PT_INTERP: it would need the user's glibc
            raise BundleError("the Linux server is not statically linked")


def talk(command: list[str], requests: list[dict]) -> dict[int, dict]:
    """Send requests over stdio, close stdin and return the results by id."""
    lines = "".join(json.dumps(request) + "\n" for request in requests)
    done = subprocess.run(command, input=lines.encode(), capture_output=True, timeout=120)
    if done.returncode != 0:
        raise BundleError(f"the server exited with {done.returncode}: {done.stderr.decode(errors='replace')}")
    answers = {}
    for line in done.stdout.decode("utf-8").splitlines():
        answer = json.loads(line)
        if "result" not in answer:
            raise BundleError(f"the server refused a request: {line}")
        answers[answer["id"]] = answer["result"]
    missing = [r["id"] for r in requests if "id" in r and r["id"] not in answers]
    if missing:
        raise BundleError(f"no answer to requests {missing}")
    return answers


def handshake() -> list[dict]:
    return [
        {"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {
            "protocolVersion": "2025-11-25", "capabilities": {},
            "clientInfo": {"name": "chematic-mcpb-check", "version": "1"}}},
        {"jsonrpc": "2.0", "method": "notifications/initialized"},
        {"jsonrpc": "2.0", "id": 2, "method": "tools/list"},
    ]


def server_tools(command: list[str]) -> tuple[str, list[dict]]:
    answers = talk(command, handshake())
    tools = [{"name": t["name"], "description": t["description"]} for t in answers[2]["tools"]]
    return answers[1]["serverInfo"]["version"], tools


def write_bundle(output: Path, manifest: dict, servers: dict[str, Path]) -> None:
    """Write the archive with fixed dates and, for the servers, the executable bit."""
    files = [("manifest.json", (json.dumps(manifest, indent=2, ensure_ascii=False) + "\n").encode(), 0o644)]
    files += [(f"licenses/{p.name}", p.read_bytes(), 0o644) for p in sorted(LICENSES.iterdir())]
    files += [(SERVERS[name], path.read_bytes(), 0o755) for name, path in sorted(servers.items())]
    with zipfile.ZipFile(output, "w") as archive:
        for name, data, mode in files:
            info = zipfile.ZipInfo(name, (1980, 1, 1, 0, 0, 0))
            info.create_system = 3
            info.external_attr = (0o100000 | mode) << 16
            info.compress_type = zipfile.ZIP_DEFLATED
            archive.writestr(info, data, compresslevel=9)


def pack(servers: dict[str, Path], output: Path) -> None:
    for name, path in servers.items():
        check_binary(name, path.read_bytes())
    servers["linux"].chmod(0o755)
    version, tools = server_tools([str(servers["linux"].resolve())])
    if version != workspace_version():
        raise BundleError(f"the server is version {version}, the workspace {workspace_version()}")
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    manifest["version"] = version
    manifest["tools"] = tools
    output.parent.mkdir(parents=True, exist_ok=True)
    write_bundle(output, manifest, servers)


def extract(bundle: Path, target: Path) -> dict:
    with zipfile.ZipFile(bundle) as archive:
        archive.extractall(target)
        for info in archive.infolist():
            (target / info.filename).chmod(info.external_attr >> 16 & 0o777)
    return json.loads((target / "manifest.json").read_text(encoding="utf-8"))


def client_command(manifest: dict, directory: Path, platform: str) -> list[str]:
    config = manifest["server"]["mcp_config"]
    config = {**config, **config.get("platform_overrides", {}).get(platform, {})}
    return [part.replace("${__dirname}", str(directory)) for part in (config["command"], *config["args"])]


def smoke(command: list[str], version: str, tools: list[str] | None = None) -> None:
    def call(number: int, name: str, arguments: dict) -> dict:
        return {"jsonrpc": "2.0", "id": number, "method": "tools/call",
                "params": {"name": name, "arguments": arguments}}

    answers = talk(command, handshake() + [
        call(3, "representation_router", {"smiles": ASPIRIN, "task": "identification"}),
        call(4, "smarts_match", {"smiles": ASPIRIN, "smarts": "C(=O)[OX2H1]"}),
        call(5, "generate_3d", {"smiles": "CCO"}),
    ])
    if answers[1]["serverInfo"]["version"] != version:
        raise BundleError(f"the server is version {answers[1]['serverInfo']['version']}, expected {version}")
    names = [tool["name"] for tool in answers[2]["tools"]]
    if tools is not None and names != tools:
        raise BundleError("the manifest and the server list different tools")
    results = {}
    for number in (3, 4, 5):
        if answers[number].get("isError"):
            raise BundleError(f"a tool call failed: {answers[number]}")
        results[number] = json.loads(answers[number]["content"][0]["text"])
    if results[3]["representation"] != ASPIRIN_INCHI:
        raise BundleError(f"wrong InChI: {results[3]}")
    if results[5]["atom_count"] != 3:
        raise BundleError(f"wrong 3D result: {results[5]}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    packing = commands.add_parser("pack")
    for name in SERVERS:
        packing.add_argument(f"--{name}", type=Path, required=True)
    packing.add_argument("--output", type=Path, required=True)
    testing = commands.add_parser("smoke")
    testing.add_argument("file", type=Path, help="a .mcpb file or a server binary")
    args = parser.parse_args()
    try:
        if args.command == "pack":
            pack({name: getattr(args, name) for name in SERVERS}, args.output)
        elif args.file.suffix == ".mcpb":
            with tempfile.TemporaryDirectory() as directory:
                manifest = extract(args.file, Path(directory))
                command = client_command(manifest, Path(directory), sys.platform)
                smoke(command, manifest["version"], [tool["name"] for tool in manifest["tools"]])
        else:
            smoke([str(args.file.resolve())], workspace_version())
    except BundleError as error:
        print(f"mcpb: {error}", file=sys.stderr)
        return 1
    print("mcpb: ok")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
