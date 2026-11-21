# Provenance: ChEMBL approved-drug set

Appended by `pipeline/02_library/01_fetch_chembl.py`; do not edit by hand.


## max_phase = 4, retrieved 2026-11-01T16:31:36Z

- ChEMBL release: **ChEMBL_37**, release date 2026-05-01
  (from `https://www.ebi.ac.uk/chembl/api/data/status.json`, not assumed)
- Query: `https://www.ebi.ac.uk/chembl/api/data/molecule.json?max_phase=4&limit=1000&only=molecule_chembl_id,pref_name,molecule_type,structure_type,inorganic_flag,polymer_flag,natural_product,prodrug,oral,parenteral,topical,black_box_warning,withdrawn_flag,first_approval,max_phase,molecule_structures,molecule_properties`
- Records returned: 4225
- Terms: ChEMBL data are released under CC BY-SA 3.0.
- Definition: `max_phase = 4` is ChEMBL's flag for a compound approved in at least one jurisdiction it tracks. It is not a single regulator's list.
- SHA-256 `molecule_max_phase_4_combined.json`: `b63e73d02bb296f64efa3f45cdb7ebea0e7328aa01100e84984362e2e547b8a9`
- Pages, as received:
  - `molecule_max_phase_4_offset_00000.json` (1000 records): `f50246fac422965bcfe3af95c74cbc8724e8a742b3bcafdf746e849684c2dd62`
  - `molecule_max_phase_4_offset_01000.json` (1000 records): `c1dbf57bed64f025b20c340527a5775a9c9e7348d6df26376310e48779364ce2`
  - `molecule_max_phase_4_offset_02000.json` (1000 records): `0d0446b5a1523c3532f52a06b68f9fc95bdfa0453fdc5b2b3ea1f4a86c5782f9`
  - `molecule_max_phase_4_offset_03000.json` (1000 records): `892bd16ba867bd5fca7774a2f8672bc44bc3504748f993a6401514419e76e349`
  - `molecule_max_phase_4_offset_04000.json` (225 records): `fa9e10333e0d17bca5177221df9d4df533d588a0ae3bd6ca6d2b8f6c1b3786fa`
