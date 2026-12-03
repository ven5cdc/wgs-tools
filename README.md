# wgs-tools

Prototype for viewing PLASMAR predictions alongside existing NCBI Pathogen Detection metadata. A local Python script joins an Isolates Browser export and an existing PLASMAR summary into one CSV. It preserves the NCBI columns and adds the original report columns with a `PLASMAR` prefix. [NCBI Isolates Browser documentation](https://www.ncbi.nlm.nih.gov/pathogens/pathogens_help/) · [PLASMAR upstream repository](https://github.com/rastanton/PLASMAR)

## Run the example

Use Python 3.10 or later. The example uses invented identifiers and values and runs offline with the Python standard library.

```sh
python join_plasmar.py --ncbi examples/isolates.csv --plasmar examples/PLASMAR_Summary.txt --output joined.csv
```

On Windows, `py` can be used in place of `python`.

## Use your exports

1. Export the NCBI Isolates Browser table as CSV. Include the `Assembly` column and any context you want in the output, such as `BioSample`, `SNP cluster`, or `AMR genotypes`. [NCBI download instructions](https://www.ncbi.nlm.nih.gov/pathogens/pathogens_help/)
2. Supply the tab-delimited `Reports/PLASMAR_Summary.txt` from an existing run. Its `ID` column contains the input assembly filename stem. An ID such as `GCA_999999991.1` links directly. For other IDs, pass `--id-map` with a CSV containing `ID,Assembly` and one row per ID, using the source assembly's exact accession and version. [PLASMAR report writer](https://github.com/rastanton/PLASMAR/blob/main/scripts/PLASMAR_Summary_Report.py)
3. Run the command above with your input paths and an output filename. Use the printed status counts and the `PLASMAR link status` column to review coverage.

| Status | Meaning |
| --- | --- |
| `matched` | The exact versioned NCBI assembly accession has a PLASMAR summary row. |
| `no_plasmar_row` | The NCBI row has a versioned assembly accession with no corresponding row in this report. The dataset alone cannot distinguish an assembly omitted from the run from an assembly that produced no summary row. |
| `no_versioned_assembly` | The NCBI row has a blank or unsupported assembly identifier. |
| `no_ncbi_row` | The PLASMAR row resolves to a versioned assembly accession absent from the selected NCBI export. |
| `unmapped_plasmar_id` | The report ID requires an explicit mapping to a versioned assembly accession. |

If PLASMAR reports multiple rows for an assembly, the output repeats the matching NCBI metadata for each report row. If multiple NCBI records share the same assembly, the same assembly-level report rows accompany each record. The script uses exact accession versions and keeps GenBank (`GCA_`) and RefSeq (`GCF_`) identifiers distinct. Track the input exports, the PLASMAR version, and the run settings alongside the output when reproducing a join.

Interpret PLASMAR scores as model predictions. Confirmation of plasmid identity or epidemiologic linkage requires independent evidence. [PLASMAR report descriptions](https://github.com/rastanton/PLASMAR#readme)
