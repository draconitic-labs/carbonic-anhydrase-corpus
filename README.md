# Human alpha-carbonic anhydrase evidence corpus

The corpus brings together 120 records for 15 related human proteins in the alpha-carbonic anhydrase family. It uses fixed releases of the source databases, so you can trace each record back to the version used in the analysis.

## Find the data

[`corpus/corpus.json`](corpus/corpus.json) contains all 120 records. [`family.json`](corpus/family.json) gives a profile for each protein, including the four with no experimental structure listed in this UniProt release.

You can also load one type of evidence at a time.

- [80 experimental structure mappings](corpus/structures.json) link Protein Data Bank (PDB) entries to the corresponding UniProt accessions through SIFTS.
- [28 activity records](corpus/activities.json) come from ChEMBL assays that identify one exact human protein as the target.
- [12 reaction assignments](corpus/reactions.json) pair a UniProt annotation with an equation from Rhea.

The [source inventory](corpus/source-snapshots.json) records the original URLs, retrieval details, release versions and SHA-256 checksums. The [raw responses](raw/) come from the official database APIs.

## What the records establish

UniProt identifies CA8, CA10 and CA11 as relatives that lack catalytic activity. ChEMBL still lists measurements for CA11 as a direct target. The corpus retains those records and marks them `CATALYTIC_STATUS_MISMATCH`. They do not establish that CA11 catalyzes the reaction in Rhea.

Assay descriptions and parameters come from the source. Unreported details such as pH, temperature, construct or protocol remain absent or `null`. Before comparing measurements, check that the target, construct, parameter type, relation, unit, assay format, conditions and molecular form are compatible.

## Selection policy

### Structures

CA2 has many more published structures than most of its relatives. A quota for each protein keeps CA2 from dominating the collection. The number of entries for a protein reflects that selection, and coverage varies across the family.

For each protein, the builder groups UniProt's PDB references by experimental method and resolution range. It sorts each group by PDB identifier and takes one entry from each group in turn. PDBe SIFTS must map every selected entry to the exact UniProt accession.

### Activities

For each target, the builder orders confidence-9 direct assays by assay identifier and reads the first 50. A qualifying target must be a human `SINGLE PROTEIN` component with the exact UniProt accession in the pinned release.

The builder inspects the first qualifying assays up to the target's quota plus ten. From each it takes the earliest activity identifier that meets all three conditions.

- The source reports a standardized value, unit and relation.
- The record has neither a potential-duplicate flag nor a data-validity comment.
- The compound has an exact InChIKey.

Each record keeps the ChEMBL identifiers for the observed molecular form and its parent. The order of selection is independent of the measured value or potency.

### Reactions

Each protein with a catalytic annotation contributes one assignment. Its UniProt catalytic-activity comment must cite `RHEA:10748`. The equation comes from a separate snapshot of the Rhea entry.

## Rebuild and verify

Run these commands from the repository root.

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
make build
make test
```

`make build` reuses existing snapshots and downloads missing ones. `make test` validates the corpus and runs the tests.

To reproduce the checked-in data without network access, use `make offline` in place of `make build`. Use `make refresh` only when you intend to replace the snapshots with live responses. That can change the resulting release.

## Licences

The [Apache 2.0 license](LICENSE) covers `scripts/`, `tests/`, `schema/` and the `Makefile`. Each data record has its own `license` and `license_url` fields.

- **CC BY-SA 3.0** covers `corpus/activities.json`, the `assay_activity` records in `corpus/corpus.json` and `raw/chembl/**`. These come from ChEMBL release 37 (doi:10.6019/CHEMBL.database.37).
- **CC BY 4.0** covers the protein profiles, structure mappings and reaction assignments that reproduce UniProtKB entries, cross-references and annotations. It also covers the UniProt and Rhea snapshots.
- **CC0 1.0** applies to the PDBe and wwPDB data in `raw/pdbe/`.

[NOTICE](NOTICE) and [`corpus/licenses.json`](corpus/licenses.json) give the attribution for each source. [LICENSES/](LICENSES/) contains the full legal texts.
