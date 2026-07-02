# Data

Data files are not tracked in git due to size. Download them from the [DepMap Portal](https://depmap.org/portal/download/all/).

## Required Files

| File | Source | Size | Description |
|------|--------|------|-------------|
| `PRISM_Repurposing_Secondary_AUC.csv` | [PRISM Repurposing Secondary Screen](https://depmap.org/portal/download/all/) | 8 MB | AUC values: 727 cell lines x 1,493 compounds |
| `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv` | [DepMap 24Q4](https://depmap.org/portal/download/all/) | 514 MB | Log2(TPM+1) expression: 1,739 models x 19,208 genes |
| `OmicsSomaticMutationsMatrixDamaging.csv` | [DepMap 24Q4](https://depmap.org/portal/download/all/) | 145 MB | Binary damaging mutation matrix: 1,939 models |
| `OmicsSomaticMutationsMatrixHotspot.csv` | [DepMap 24Q4](https://depmap.org/portal/download/all/) | 4 MB | Binary hotspot mutation matrix: 1,939 models |
| `Model_annotations.csv` | [DepMap 24Q4](https://depmap.org/portal/download/all/) | 679 KB | Cell line metadata: lineage, subtype, source |

## Download Instructions

1. Go to the [DepMap Downloads page](https://depmap.org/portal/download/all/)
2. Search for each file name and download it
3. Place all files in this `data/` directory

Alternatively, use the DepMap API:

```python
import requests

files = {
    "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv": "RELEASE_ID",
    "OmicsSomaticMutationsMatrixDamaging.csv": "RELEASE_ID",
    "OmicsSomaticMutationsMatrixHotspot.csv": "RELEASE_ID",
    "Model.csv": "RELEASE_ID",
}

for filename, release_id in files.items():
    # Check depmap.org/portal/download/all/ for current release IDs
    url = f"https://depmap.org/portal/api/download?file_name={filename}&release={release_id}"
    resp = requests.get(url)
    with open(filename, "wb") as f:
        f.write(resp.content)
```

Note: The PRISM Repurposing Secondary AUC file is from the PRISM Repurposing project, not the quarterly DepMap releases. Search for "PRISM Repurposing" on the downloads page.
