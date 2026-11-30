"""Access separation and exact-file preservation without a live CSD licence."""
import hashlib
import json
from pathlib import Path
import tempfile
import types
import unittest
from unittest.mock import patch
import zipfile

from CoREMOF import csd_access as access


class CSDAccessTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def package(self, subset="modified", *, bad_cif=False, extra_cif=False):
        data = b"data_example\n# exact frozen bytes\n"
        member = "cifs/2000[Cu][pcu]3[ASR]1.cif"
        record = {"structure_id": "2000[Cu][pcu]3[ASR]1", "cif_file": member,
                  "size_bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}
        manifest = {"source_database": "CSD", "modification_status": subset.upper(),
                    "structure_count": 1, "records": [record]}
        manifest_data = json.dumps(manifest).encode()
        spec = access.csd_collection_info(subset)
        archive = self.root / (subset + ".zip")
        with zipfile.ZipFile(archive, "w") as zipped:
            zipped.writestr(spec["archive_root"] + "/manifests/ccdc_package_manifest.json", manifest_data)
            zipped.writestr(spec["archive_root"] + "/" + member,
                            data.replace(b"frozen", b"broken") if bad_cif else data)
            if extra_cif:
                zipped.writestr(spec["archive_root"] + "/cifs/extra.cif", data)
        pins = {"structure_count": 1, "sha256": hashlib.sha256(archive.read_bytes()).hexdigest(),
                "manifest_sha256": hashlib.sha256(manifest_data).hexdigest()}
        return archive, pins, member, data

    def test_modified_preserves_bytes_without_importing_ccdc(self):
        archive, pins, member, data = self.package()
        with patch.dict(access._COLLECTIONS, modified=pins), patch.dict("sys.modules", ccdc=None):
            result = access.import_csd_release(archive, self.root / "output", subset="modified")
        self.assertEqual((result / member).read_bytes(), data)
        receipt = json.loads((result / "manifests/csd_import_receipt.json").read_text())
        self.assertFalse(receipt["local_csd_access_checked"])
        self.assertFalse(receipt["credentials_collected"])
        self.assertTrue(receipt["all_cif_hashes_verified"])

    def test_unmodified_fails_without_local_api_before_output(self):
        archive, pins, _, _ = self.package("unmodified")
        with patch.dict(access._COLLECTIONS, unmodified=pins), patch.dict("sys.modules", ccdc=None):
            with self.assertRaisesRegex(access.CSDAccessError, "activate your own licence"):
                access.import_csd_release(archive, self.root / "output", subset="unmodified")
        self.assertFalse((self.root / "output").exists())

    def test_unmodified_uses_local_ccdc_reader_and_closes_it(self):
        archive, pins, member, data = self.package("unmodified")
        calls = []

        class Reader:
            def __init__(self, name):
                calls.append(("open", name))

            def __len__(self):
                return 10

            def close(self):
                calls.append(("close",))

        ccdc = types.SimpleNamespace(io=types.SimpleNamespace(EntryReader=Reader))
        with patch.dict(access._COLLECTIONS, unmodified=pins), patch.dict("sys.modules", ccdc=ccdc):
            result = access.import_csd_release(archive, self.root / "output", subset="unmodified")
        self.assertEqual(calls, [("open", "CSD"), ("close",)])
        self.assertEqual((result / member).read_bytes(), data)

    def test_api_failure_redacts_details_and_closes_reader(self):
        calls = []

        class Reader:
            def __init__(self, name):
                pass

            def __len__(self):
                raise RuntimeError("sensitive local configuration")

            def close(self):
                calls.append("close")

        ccdc = types.SimpleNamespace(io=types.SimpleNamespace(EntryReader=Reader))
        with patch.dict("sys.modules", ccdc=ccdc):
            with self.assertRaises(access.CSDAccessError) as context:
                access.check_local_csd_access()
        self.assertNotIn("sensitive", str(context.exception))
        self.assertEqual(calls, ["close"])

    def test_wrong_archive_or_version_never_publishes(self):
        archive, pins, _, _ = self.package()
        with self.assertRaisesRegex(access.CSDAccessError, "exact CSD release"):
            access.import_csd_release(archive, self.root / "output", subset="modified")
        with self.assertRaisesRegex(access.CSDAccessError, "Unknown"):
            access.import_csd_release(archive, self.root / "output", subset="modified", version="latest")
        self.assertFalse((self.root / "output").exists())

    def test_cif_tampering_or_extra_members_rejected_even_with_pinned_zip(self):
        for options in ({"bad_cif": True}, {"extra_cif": True}):
            archive, pins, _, _ = self.package(**options)
            with patch.dict(access._COLLECTIONS, modified=pins):
                with self.assertRaises(access.CSDAccessError):
                    access.import_csd_release(archive, self.root / "output", subset="modified")
            self.assertFalse((self.root / "output").exists())

    def test_destination_is_not_overwritten(self):
        output = self.root / "output"
        output.mkdir()
        (output / "keep").write_text("existing result")
        with self.assertRaises(FileExistsError):
            access.import_csd_release("absent.zip", output, subset="unmodified")
        self.assertEqual((output / "keep").read_text(), "existing result")

    def test_no_claim_of_remote_hosting(self):
        for subset, count in (("modified", 13001), ("unmodified", 4248)):
            info = access.csd_collection_info(subset)
            self.assertEqual(info["structure_count"], count)
            self.assertIsNone(info["collection_url"])


if __name__ == "__main__":
    unittest.main()
