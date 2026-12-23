# amRdata 0.99.0.0000

## Breaking changes

Use the current names below in scripts and namespace-qualified calls.

| Previous name | Current name |
| --- | --- |
| `CDHIT2duckdb()` | `extractProteinFeatures()` |
| `HMMER2duckdb()` | `annotateProteins()` |
| `cleanData()` | `cleanGenomeData()` |
| `cleanMetaData()` | `cleanMetadata()` |
| `runDataProcessing()` | `processGenomeFeatures()` |
| `runPanaroo2Duckdb()` | `extractPangenomeFeatures()` |

## Documentation

* The README and introduction follow a species query through to a completed
  ORB. The BV-BRC statistics vignette shows how to assess metadata
  availability and shortlist species before downloading files.
