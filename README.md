# Antibody single-cysteine analysis

**Archived release (v1):** [Zenodo DOI: 10.5281/zenodo.23687418](https://doi.org/10.5281/zenodo.23687418)

Scripts and curated reproducibility materials for analysis of non-canonical cysteines in antibody sequences and human immunoglobulin germline reference data.

## Sources

- IMGT: https://www.imgt.org/
- Global Substance Registration System (GSRS): https://gsrs.ncats.nih.gov/; public snapshot dated August 6, 2026.
- Protein Data Bank (PDB): https://www.rcsb.org/; PDB 2HWZ supplies the Palivizumab sequence used in the sequence-table workflow.

Original IMGT reference FASTAs and the full GSRS export are not redistributed here. Obtain source inputs separately and retain their original versions. The committed checksum files identify the inputs used; newer exports may produce different results.

## Contents

| File or directory | Purpose |
| --- | --- |
| `analyze_germline_cys.py` | Read the IMGT reference FASTAs; produce V/J annotations, six-frame D translations and input checksums. |
| `check_duplicate_alleles.py` | Inspect duplicate allele records in the lambda V reference. |
| `make_germline_single_cys_table.py` | Assemble selected V/D/J annotations from generated intermediate tables. |
| `make_table1_summary.py` | Generate the germline summary and supplementary location table. |
| `verify_table1.py` | Independently recount the reference FASTAs and check summary counts, locations and input checksums. |
| `compare_IGHD_TableS3.py` | Compare D translations with an embedded historical Table S3 allele list; an ancillary comparison, not required to generate the main tables. |
| `Table1_germline_summary.tsv` | Curated germline summary. |
| `TableS_germline_single_cys_locations.tsv` | Germline sites and their allele memberships. |
| `germline_single_cys_table.tsv` | Selected per-allele/frame annotations. |
| `input_checksums.tsv` | SHA-256 fingerprints for the seven IMGT source inputs. |
| `extract_gsrs_proteins.py` | Extract protein records from the gzip-compressed GSRS snapshot. |
| `extract_gsrs_mabs_20260806.py` | Select antibody records and produce their sequence summary. |
| `gsrs_single_cys_imgt_20260806.py` | Number sequences with ANARCI and generate screen and review tables. |
| `extract_single_cys_domains.py` | Extract the specified cysteine-bearing variable domains, including a documented PDB-derived Palivizumab fallback. |
| `Table2_annotations.tsv` | Portable curated antibody annotations used by the S2 builder. |
| `make_table_s2.py` | Combine the finalized annotation table and local sequence inputs into auditable outputs. |
| `TableS2_results/` | Curated sequence tables, FASTA, full deposited subunits, review notes, provenance and input checksums. |

## Requirements

Use Python 3.9 or newer for the standard-library workflows. The two ANARCI scripts require a working installation of ANARCI and its HMMER runtime/database. Check the intended environment before running them:

```bash
python -c "from anarci import anarci; print('ANARCI import ready')"
```

Successful import alone does not verify the external numbering runtime. Record the Python, ANARCI and HMMER versions when rerunning. Optional Excel output from `make_table_s2.py --xlsx` additionally requires `openpyxl`. PyMOL is not required for these sequence workflows.

## Reproduce the germline tables

Commands below start in the repository root. Work in a separate directory because the historical scripts use filenames relative to the current working directory and can overwrite generated files.

```bash
mkdir -p work/germline
```

Obtain the corresponding human germline reference sequences from [IMGT](https://www.imgt.org/), then save them locally in `work/germline/` using the filenames below. Original IMGT reference files are not included in this repository.

| Segment | Input | Sequence format |
| --- | --- | --- |
| IGHV | `hv-imgt-480.fas` | IMGT-gapped amino acids |
| IGKV | `kv-imgt-140.fas` | IMGT-gapped amino acids |
| IGLV | `lv-imgt-133.fas` | IMGT-gapped amino acids |
| IGHJ | `hj-imgt.fas` | Amino acids |
| IGKJ | `kj-imgt.fas` | Amino acids |
| IGLJ | `lj-imgt.fas` | Amino acids |
| IGHD | `IGHD.fas.fasta` | Nucleotides |

Preserve IMGT header annotations and V-region alignment gaps. Run:

```bash
cd work/germline
python ../../check_duplicate_alleles.py
python ../../analyze_germline_cys.py
cd germline_cys_results
python ../../../make_germline_single_cys_table.py
python ../../../make_table1_summary.py
```

From this results directory, compare the regenerated files with the committed references and then run the independent verifier:

```bash
cmp input_checksums.tsv ../../../input_checksums.tsv &&
cmp Table1_germline_summary.tsv ../../../Table1_germline_summary.tsv &&
cmp TableS_germline_single_cys_locations.tsv ../../../TableS_germline_single_cys_locations.tsv &&
cmp germline_single_cys_table.tsv ../../../germline_single_cys_table.tsv &&
python ../../../verify_table1.py
```

`cmp` is silent on identical files. Investigate differences before replacing reference outputs. The verifier expects the source FASTAs one directory above its working directory. The optional historical comparison can be run here with `python ../../../compare_IGHD_TableS3.py`.

The summary uses complete references annotated exactly `F`. Eligible V references must retain canonical Cys23 and Cys104; the selected V category has one additional cysteine. Selected J translations contain one cysteine. For D segments, each allele is counted once per orientation if at least one unambiguous translation contains exactly one cysteine. All three offsets are evaluated in each orientation; stop-containing frames are retained in this coding-potential analysis. D results do not establish productive rearrangement or expressed usage. Percentages describe eligible reference alleles, not individuals or population frequencies. V alignment columns beyond Cys104 are retained explicitly as alignment-column annotations.

## Reproduce GSRS extraction and numbering

Start again in the repository root. Place the original gzip-compressed `dump-public-2026-08-06.gsrs` in `work/gsrs/`:

```bash
mkdir -p work/gsrs
cd work/gsrs
python ../../extract_gsrs_proteins.py
python ../../extract_gsrs_mabs_20260806.py
python ../../gsrs_single_cys_imgt_20260806.py
python ../../extract_single_cys_domains.py
```

The first script reports invalid JSON records it skips; retain that console output and investigate any unexpected parsing failures. The extraction includes specified antibody protein types. The subsequent two-sequence screen applies narrower eligibility rules in its source code; the curated sequence table is not identical to that screening cohort. Retain the generated QC tables when reviewing a rerun.

The domain extractor uses a fixed list of identifiers and expected IMGT positions. It selects the cysteine-bearing domain, not every VH/VL domain in each construct. Its Palivizumab fallback is a sequence supplied from PDB 2HWZ; the S2 builder separately checks that sequence against the PDB SEQRES records.

## Rebuild the curated sequence tables

`make_table_s2.py` reads the included `Table2_annotations.tsv`, which contains the curated target, germline, origin, status and selected-site annotations. The script copies these annotations rather than inferring them. A manuscript Word table is not required. The original DOCX input remains supported for compatibility. The TSV preserves the annotation fields from the committed `TableS2_results/TableS2.tsv`; it does not reassign germlines or origins.

The `--inputs` argument accepts a ZIP or a directory containing these five files directly:

- `gsrs_mabs_20260806.jsonl`
- `gsrs_single_cys_imgt_20260806.tsv`
- `table23_single_cys_domains.tsv`
- `table23_single_cys_domains.fasta`
- `2HWZ.pdb`

The first four are generated by the GSRS workflow; obtain the PDB file separately. Starting from the repository root, for example:

```bash
python make_table_s2.py \
  --table2 Table2_annotations.tsv \
  --inputs /path/to/sequence-inputs \
  --out work/TableS2_rebuilt
```

Choose an empty output directory; the builder refuses to overwrite a nonempty one. The committed `TableS2_results/input_checksums.tsv` records the original input fingerprints. That directory's `provenance.json` and `README.txt` explain the output fields and source policies. The committed S2 results were originally generated from the annotation DOCX, so their input-checksum file retains that original source fingerprint. Rebuilding with the included TSV records its checksum instead; the curated annotation and sequence tables are unchanged. Reproducing upstream extraction and numbering still requires the original source inputs.

The S2 builder checks sequences against local source records and reuses existing IMGT annotations; it does not run ANARCI again or establish mutation mechanisms. Sequential sequence indices are distinct from IMGT positions. Full GSRS subunits can include constant regions and fusion partners. An additional cysteine in a sequence does not by itself establish its chemical state or functional effect.

## Licensing

Analysis scripts are licensed under the MIT License in LICENSE.

Original curated annotations and tables are licensed under Creative Commons Attribution 4.0 International:
https://creativecommons.org/licenses/by/4.0/

These licenses do not replace the terms applicable to third-party source material from IMGT, GSRS or the PDB.

## Citation and contact

Repository: https://github.com/praba-ponraj/antibody-single-cysteine-analysis

Reserved Zenodo DOI: 10.5281/zenodo.23687418. This identifier will be registered when the Zenodo record is published.

Prabakaran Ponraj  
https://github.com/praba-ponraj
