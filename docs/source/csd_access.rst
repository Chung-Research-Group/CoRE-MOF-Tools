Exact CSD collections
=========================

The final 2026 CoRE-MOF-COD collection contains 13,001 modified CSD CIFs and
4,248 unmodified CSD CIFs. These are separate access routes:

* Modified: obtain the collection from CCDC using a website account, following
  the previous CoRE MOF distribution model. A paid CSD licence and the CSD
  Python API are not required by the importer.
* Unmodified: activate your own CSD licence locally using CCDC's Software
  Activation tool, or your institution's CCDC licence server. Install the CSD
  Python API and database. CoRE-MOF-Tools uses that local API and never asks for,
  stores or sends your licence key, CCDC password or account token.

The `2025 deposit <https://zenodo.org/records/15621349>`_ documents this
account-versus-licence distinction. CCDC's
`downloads page <https://www.ccdc.cam.ac.uk/support-and-resources/downloads/>`_
lists the modified collection under CC BY-NC-SA 4.0 and requires a valid CSD
licence for the unmodified collection. The exact 2026 packages are prepared;
their current CCDC hosting location and collection-specific terms still need
confirmation. The existing downloads page must not be assumed to contain the
2026 files. The API reports ``collection_url=None`` until that is confirmed.

Obtain and import the frozen files
--------------------------------------

CCDC handles website sign-in and download permissions. After downloading the
authorized ZIP locally, use:

.. code-block:: python

   from CoREMOF.csd_access import csd_collection_info, import_csd_release

   print(csd_collection_info("modified"))
   collection = import_csd_release(
       "CoRE-MOF-COD_CSD_modified_cifs_20261001_topology_v2.zip",
       "CoRE-MOF-COD-CSD-modified-2026",
       subset="modified",
       version="2026-topology-v2",
   )

For the unmodified collection, first follow
`CCDC's activation instructions <https://support.ccdc.cam.ac.uk/support/solutions/articles/103000306178-how-do-i-activate-the-software-after-installation->`_.
Activation is performed directly with CCDC, not through a CoRE-MOF service.
Then run in the Python environment containing the CSD Python API:

.. code-block:: python

   from CoREMOF.csd_access import check_local_csd_access, import_csd_release

   check_local_csd_access()
   collection = import_csd_release(
       "CoRE-MOF-COD_CSD_unmodified_cifs_20261001_topology_v2.zip",
       "CoRE-MOF-COD-CSD-unmodified-2026",
       subset="unmodified",
       version="2026-topology-v2",
   )

The importer checks the ZIP checksum, the pinned collection manifest, exact
membership, and every CIF's size and SHA-256. It retains current CoRE IDs and
original CIF bytes, writes a verification receipt, and never overwrites an
existing destination. These packages contain CIFs and their supporting
manifests; they are not complete metadata releases for
``CoREMOFDataset.from_release``. Access rights are enforced by CCDC; the local
API availability check is not a transferable entitlement or redistribution
permission.

Why a refcode export is different
-------------------------------------

``CoREMOF.structure.download_from_CSD`` exports from the user's installed CSD
version. It already uses local CCDC licence handling and collects no licence
key. It does not select the frozen CoRE-MOF-COD release or reproduce its CIF
serialization, annotations or curated variants. Do not rename arbitrary live
exports as verified final-release CIFs. Use the pinned collection importer for
the exact files. No structure cleaning, charge prediction or new scientific
calculation is performed by this import workflow.

.. automodule:: CoREMOF.csd_access
   :members: csd_collection_info, check_local_csd_access, import_csd_release, CSDAccessError
