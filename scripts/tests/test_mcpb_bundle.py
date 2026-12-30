import json
import struct
import tempfile
import unittest
import zipfile
from pathlib import Path

from scripts.release import mcpb_bundle as m


def fat(*cpus):
    return b"\xca\xfe\xba\xbe" + struct.pack(">I", len(cpus)) + b"".join(
        struct.pack(">5I", cpu, 0, 0, 0, 0) for cpu in cpus)


def elf(*segments, machine=62):
    head = bytearray(64)
    head[:5] = b"\x7fELF\x02"
    head[18:20] = struct.pack("<H", machine)
    head[32:40] = struct.pack("<Q", 64)
    head[54:58] = struct.pack("<HH", 56, len(segments))
    return bytes(head) + b"".join(struct.pack("<I", kind).ljust(56, b"\0") for kind in segments)


class CheckBinary(unittest.TestCase):
    def test_portable_binaries_pass(self):
        m.check_binary("darwin", fat(m.CPU_X86_64, m.CPU_ARM64))
        m.check_binary("win32", b"MZ kernel32.dll")
        m.check_binary("linux", elf(1, 2))

    def test_binaries_that_need_something_from_the_user_are_refused(self):
        for platform, data in [
            ("darwin", b"\xcf\xfa\xed\xfe"),
            ("darwin", fat(m.CPU_ARM64)),
            ("win32", b"MZ VCRUNTIME140.dll"),
            ("win32", b"\x7fELF"),
            ("linux", elf(1, 3)),
            ("linux", elf(1, machine=183)),
            ("linux", b"MZ"),
        ]:
            with self.subTest(platform=platform, data=data[:8]), self.assertRaises(m.BundleError):
                m.check_binary(platform, data)


class Bundle(unittest.TestCase):
    def setUp(self):
        self.manifest = json.loads(m.MANIFEST.read_text(encoding="utf-8"))

    def test_every_platform_of_the_manifest_starts_its_packed_server(self):
        self.assertEqual(set(self.manifest["compatibility"]["platforms"]), set(m.SERVERS))
        self.assertIn(self.manifest["server"]["entry_point"], m.SERVERS.values())
        for platform, server in m.SERVERS.items():
            command = m.client_command(self.manifest, Path("/x"), platform)
            self.assertEqual(command, [f"{Path('/x')}/{server}"])

    def test_pack_fills_in_what_the_template_leaves_out(self):
        self.assertNotIn("version", self.manifest)
        self.assertNotIn("tools", self.manifest)

    def test_archive_is_reproducible_and_keeps_servers_executable(self):
        with tempfile.TemporaryDirectory() as d:
            servers = {}
            for name in m.SERVERS:
                servers[name] = Path(d, name)
                servers[name].write_bytes(name.encode())
            a, b = Path(d, "a.mcpb"), Path(d, "b.mcpb")
            m.write_bundle(a, self.manifest, servers)
            m.write_bundle(b, self.manifest, servers)
            self.assertEqual(a.read_bytes(), b.read_bytes())
            with zipfile.ZipFile(a) as archive:
                names = set(archive.namelist())
                for server in m.SERVERS.values():
                    self.assertEqual(archive.getinfo(server).external_attr >> 16 & 0o777, 0o755)
            self.assertTrue({"manifest.json", "licenses/LICENSE-MIT", "licenses/INCHI-LICENSE"} <= names)


if __name__ == "__main__":
    unittest.main()
