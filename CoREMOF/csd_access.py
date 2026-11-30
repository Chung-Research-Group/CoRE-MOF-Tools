"""Import the exact CoRE-MOF-COD CSD collections obtained from CCDC.

CCDC handles account login and licence activation. This module never accepts,
stores or transmits account credentials or licence keys. A local CSD API check
is required for the unmodified collection; the modified collection needs no
CSD Python API installation. Neither route substitutes a live refcode export
for the release's frozen CIFs.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
import zipfile

from ._legacy_retrieval import _directory_path, _validated_members
from ._transactions import publish_directory


RELEASE_VERSION = "2026-topology-v2"
CCDC_DOWNLOADS = "https://www.ccdc.cam.ac.uk/support-and-resources/downloads/"
CCDC_ACTIVATION = "https://support.ccdc.cam.ac.uk/support/solutions/articles/103000306178-how-do-i-activate-the-software-after-installation-"
_COLLECTIONS = {
    "modified": {
        "structure_count": 13001,
        "sha256": "c2c9aff0c4e158918ab0aa9f4015f857c1e7f7f90368569d6ee106236a4a5d50",
        "manifest_sha256": "78b5e46f7b78f15c02cb7cfeabf991a8b2e2b39a8923999f6143b7757d2cb2fc",
    },
    "unmodified": {
        "structure_count": 4248,
        "sha256": "0f846485ffed7bfc479ccffcb9b0352d5a72bdb0e625ff506f0ee6afb85eb7ae",
        "manifest_sha256": "cd5546a178c77d8790dfa722eb4bdacf369b9044ea658f6c3cdf04a4420c1c0c",
    },
}


class CSDAccessError(ValueError):
    """CSD access or exact collection verification failed."""


def csd_collection_info(subset, *, version=RELEASE_VERSION):
    """Return the exact collection identity and access route, without CIFs.

    The 2026 CCDC hosting URL is not yet confirmed. The downloads-page URL
    identifies the provider, not a claim that this version is hosted there.
    """
    if version != RELEASE_VERSION or subset not in _COLLECTIONS:
        raise CSDAccessError("Unknown CSD collection version or subset")
    stem = f"CoRE-MOF-COD_CSD_{subset}_cifs_20261001_topology_v2"
    return dict(_COLLECTIONS[subset], version=version, subset=subset,
                archive_name=stem + ".zip", archive_root=stem,
                ccdc_downloads_page=CCDC_DOWNLOADS, collection_url=None,
                hosting_status="awaiting_confirmed_2026_ccdc_location",
                access_route="ccdc_account" if subset == "modified" else "local_csd_licence")


def check_local_csd_access():
    """Check the user's already activated local CSD API and database.

    Activate using CCDC's own Software Activation tool (or an institutional
    licence server) before calling this function. Licence credentials never
    pass through CoRE-MOF-Tools. Opening CSD invokes CCDC's access checks;
    this is an availability probe, not an independent licence certificate.
    """
    reader = None
    try:
        from ccdc import io
        reader = io.EntryReader("CSD")
        if len(reader) < 1:
            raise RuntimeError("CSD database has no entries")
    except Exception:
        # Do not relay environment-specific messages that may contain secrets.
        raise CSDAccessError(
            "Local CSD access failed. Install the CSD Python API and database, "
            "then activate your own licence directly with CCDC: " + CCDC_ACTIVATION
        ) from None
    finally:
        if reader is not None:
            reader.close()
    return {"local_csd_access": True, "credentials_collected": False}


def _sha256(stream):
    digest = hashlib.sha256()
    for block in iter(lambda: stream.read(1024 * 1024), b""):
        digest.update(block)
    return digest.hexdigest()


def _verify_collection(archive, spec):
    members = _validated_members(archive)
    root = Path(spec["archive_root"])
    paths = {}
    for info, path in members:
        if info.is_dir():
            continue
        if root not in path.parents:
            raise CSDAccessError("Unexpected collection archive root")
        paths[path.relative_to(root).as_posix()] = info
    manifest_name = "manifests/ccdc_package_manifest.json"
    if manifest_name not in paths:
        raise CSDAccessError("Missing CCDC collection manifest")
    data = archive.read(paths[manifest_name])
    if hashlib.sha256(data).hexdigest() != spec["manifest_sha256"]:
        raise CSDAccessError("Collection manifest checksum mismatch")
    manifest = json.loads(data)
    if (manifest["source_database"] != "CSD"
            or manifest["modification_status"] != spec["subset"].upper()
            or manifest["structure_count"] != spec["structure_count"]):
        raise CSDAccessError("Collection identity mismatch")
    records = manifest["records"]
    ids = {record["structure_id"] for record in records}
    expected_cifs = {record["cif_file"] for record in records}
    actual_cifs = {name for name in paths if name.endswith(".cif")}
    if (len(records) != spec["structure_count"] or len(ids) != len(records)
            or len(expected_cifs) != len(records) or expected_cifs != actual_cifs):
        raise CSDAccessError("CSD collection membership mismatch")
    for record in records:
        info = paths[record["cif_file"]]
        if info.file_size != record["size_bytes"]:
            raise CSDAccessError("CIF size mismatch")
        with archive.open(info) as stream:
            if _sha256(stream) != record["sha256"]:
                raise CSDAccessError("CIF checksum mismatch")
    return paths


def import_csd_release(archive, destination, *, subset, version=RELEASE_VERSION):
    """Import a locally downloaded CCDC collection into a new directory.

    Account login/download stays on CCDC's website. For ``unmodified``, the
    user's local licensed API must also open CSD successfully. For ``modified``,
    no CSD API/licence check is made. The ZIP, manifest, exact membership and
    every CIF are checked against the selected release before publication.
    Existing outputs are never replaced. Return the new collection directory;
    this is a CIF collection, not a complete metadata release for from_release.
    """
    spec = csd_collection_info(subset, version=version)
    target = _directory_path(destination)
    if os.path.lexists(target):
        raise FileExistsError("CSD collection destination already exists")
    if subset == "unmodified":
        check_local_csd_access()
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".coremof-csd-", dir=target.parent) as temp:
        temp = Path(temp)
        # Freeze the source before checking it so a changing download cannot
        # replace bytes between the checksum pass and extraction.
        frozen = temp / "collection.zip"
        with Path(archive).open("rb") as source, frozen.open("xb") as sink:
            shutil.copyfileobj(source, sink, length=1024 * 1024)
        with frozen.open("rb") as stream:
            if _sha256(stream) != spec["sha256"]:
                raise CSDAccessError("Archive is not the selected exact CSD release")
        staged = temp / "collection"
        staged.mkdir()
        with zipfile.ZipFile(frozen) as zipped:
            paths = _verify_collection(zipped, spec)
            for name, info in paths.items():
                output = staged / name
                output.parent.mkdir(parents=True, exist_ok=True)
                with zipped.open(info) as source, output.open("xb") as sink:
                    shutil.copyfileobj(source, sink, length=1024 * 1024)
        receipt = {
            "schema_version": "coremof-csd-import/1.0", "version": version,
            "subset": subset, "structure_count": spec["structure_count"],
            "archive_sha256": spec["sha256"], "manifest_sha256": spec["manifest_sha256"],
            "all_cif_hashes_verified": True, "credentials_collected": False,
            "local_csd_access_checked": subset == "unmodified",
        }
        (staged / "manifests/csd_import_receipt.json").write_text(
            json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
        publish_directory(staged, target, overwrite=False)
    return target


__all__ = ["CSDAccessError", "csd_collection_info", "check_local_csd_access", "import_csd_release"]
