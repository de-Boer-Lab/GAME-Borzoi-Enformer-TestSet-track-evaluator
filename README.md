# Full Track Evaluator — Enformer/Borzoi Test Set Overlap

This Evaluator benchmarks track predictions against measured DNase-seq signal. It requests chromatin accessibility track predictions for K562 cell type (*homo_sapiens*) and calculates Pearson correlation and Jensen-Shannon distance as metrics of Predictor accuracy.

## Important Links

- Main GAME Repository: [de-Boer-Lab/Genomic-API-for-Model-Evaluation](https://github.com/de-Boer-Lab/Genomic-API-for-Model-Evaluation)
- GAME Documentation: [ReadTheDocs](https://genomic-api-for-model-evaluation-documentation.readthedocs.io)
- Pre-built Evaluator container image and data: [Hugging Face](https://huggingface.co/datasets/deBoerLab/Track_Evaluator_Borzoi_Enformer_TestSet)
- List of all [GAME Modules](https://github.com/de-Boer-Lab/GAME_modules)

## Overview

This evaluator:
- Sends genomic sequences drawn from the overlapping test regions of Enformer and Borzoi to Predictors and requests accessibility track predictions
- Compares predictions to a measured DNase-seq signal track (K562) (.bigWig)
- Calculates Pearson r and Jensen-Shannon distance per prediction task
- Supports both JSON and MessagePack data formats


To get started with running the pre-built container, download the container and data from Hugging Face (see [Important Links](#important-links) above).

### Running with Container

```bash
apptainer run --containall \
  -B /path/to/evaluator_data:/evaluator_data \
  -B /path/to/output:/predictions \
  track_evaluator.sif <predictor_ip> <predictor_port> /predictions
```

**Example:**
```bash
apptainer run --containall \
  -B ./evaluator_data:/evaluator_data \
  -B ./results:/predictions \
  track_evaluator.sif 192.168.1.100 8000 /predictions
```

`/evaluator_data` must contain `enformer_borzoi_test_seqs.parquet` and `ENCFF972GVB.bigWig`; the third argument is the output path inside the container (the mount target above).

### Container Build

Building is optional: you only need to build if you don't already have `track_evaluator.sif` or if you have changed the code. Build from inside `Full_track_evaluator/`, since the `.def` copies the Python files with `./` paths (the build pulls `python:3.13-slim` and pip packages, so it needs internet access):

```bash
cd Full_track_evaluator
apptainer build track_evaluator.sif track_evaluator.def
```

`evaluator_data/` is not built into the image; bind it at runtime as shown above.

## Data Preparation

The Evaluator needs two input files in `evaluator_data/`: `enformer_borzoi_test_seqs.parquet` (the 13 test-region sequences) and `ENCFF972GVB.bigWig` (the measured K562 DNase-seq signal). Both can be downloaded from Hugging Face (see [Important Links](#important-links)); the bigWig comes from ENCODE: https://www.encodeproject.org/experiments/ENCSR000EKS/. You only need `sequence_design.py` if you want to regenerate the parquet. See [`evaluator_data/README.md`](Full_track_evaluator/evaluator_data/README.md).

## Output Files

The evaluator generates two output files:

### 1. Raw Predictions JSON

`<EVALUATOR_NAME>_predictions_from_<PREDICTOR_NAME>.json`

`<EVALUATOR_NAME>` is `Enformer_Borzoi_TestSetOverlap_<build timestamp>` inside the container (from the Apptainer build date) and `Enformer_Borzoi_TestSetOverlap_dev` outside it.

Contains:
- Predictor name and metadata
- All prediction tasks and their parameters
- Predictions for each sequence

### 2. Evaluation Metrics CSV

`evaluation_summary_<EVALUATOR_NAME>.csv`

Contains:
- Evaluator name and description
- Predictor name and timestamp
- Pearson r and Jensen-Shannon distance per task
- Prediction task metadata

**Example output:**
```tsv
evaluator_name	description	predictor_name	time_stamp	metric	value	prediction_task(s)_data
Enformer_Borzoi_TestSetOverlap_20261031-001029_EDT	DNase Track Request (K562)	MyPredictor	20261031-182735.845095	pearson_r	0.872	[{...}]
Enformer_Borzoi_TestSetOverlap_20261031-001029_EDT	DNase Track Request (K562)	MyPredictor	20261031-182735.845095	Jensen-Shannon distance	0.134	[{...}]
```

## API Specification

The Evaluator communicates with Predictor services via REST API:

### Format Negotiation

```
GET /formats
```

Returns supported request and response formats.

### Prediction Request

```
POST /predict
REQUEST_FORMAT = "application/json"
RESPONSE_FORMAT = "application/msgpack"
```

**Request Body:**
```json
{
  "readout": "track",
  "prediction_tasks": [
    {
      "name": "TrackEvaluation",
      "type": "accessibility",
      "cell_type": "K562",
      "scale": "linear",
      "species": "homo_sapiens"
    }
  ],
  "sequences": {
    "chr1:100000-296608": "ATCGATCG...",
    "chr2:500000-696608": "CGATCGAT..."
  }
}
```

## Evaluation Metrics

**Pearson Correlation Coefficient (r)**
Measures the correlation between predicted and measured signal at base-pair resolution. Binned predictions are expanded to bp-level using the Predictor's reported `bin_size` and  `trim_upstream`.

**Jensen-Shannon Distance**
The square root of the Jensen-Shannon divergence (`scipy.spatial.distance.jensenshannon`) between the predicted and measured signal, each normalized to sum to 1. 0 means identical distributions.

## Scoring and NaN policy

Each metric is the mean over the 13 regions. Missing values in the bigWig are treated as 0.
A region whose expanded prediction is constant scores a Pearson r of 0.0. If any region's
Jensen-Shannon distance is undefined (an all-zero prediction or measurement), the task's
Jensen-Shannon distance is `NaN`; its Pearson r is still reported.

Both metrics are written as `NaN` for a task if the Predictor did not return a `bin_size`, the
task returned an error, any prediction is NaN, a `trim_upstream` value is negative,
`scale_prediction_actual` is not `linear` (the bigWig is linear), a region's expanded prediction
does not match its sequence length, or a returned region ID is not one that was sent.

No row is written at all if the Predictor does not return HTTP 200, if a task (other than one
that returned an error) has a different number of predictions from the number of sequences sent,
or if any task's `predictions` is empty. The raw response is still saved.

## Directory Structure

```
README.md                            # This file
Full_track_evaluator/
├── config.py                        # Configuration settings
├── evaluator_RestAPI.py             # Main evaluator script
├── data_loader.py                   # Input data loading and validation
├── evaluator_content_handler.py     # API communication logic
├── evaluator_metrics_calculator.py  # Metrics computation
├── track_evaluator.def              # Apptainer container definition
└── evaluator_data/                  # Input data (see evaluator_data/README.md)
    ├── README.md
    ├── sequence_design.py           # How the input parquet was generated
    ├── enformer_human_hg38_sequences.bed
    └── sequences_human_borzoi.bed
```


## Development
This codebase serves as a template for creating other custom track evaluators. The modular design makes it easy to adapt for different evaluation tasks.
