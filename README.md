# routine-sequence-qc-collector

## Usage

```
usage: routine-sequence-qc-collector [-h] [-c CONFIG] [--log-level LOG_LEVEL]

options:
  -h, --help            show this help message and exit
  -c CONFIG, --config CONFIG
  --log-level LOG_LEVEL
```

## Configuration

A `config-template.json` file is provided in this repo. The tool expects a json-formatted config file with these fields:

```json
{
    "analysis_by_run_dir": "/path/to/routine-sequence-qc/analysis_by_run",
    "excluded_runs_list": "/path/to/excluded_runs.csv",
    "projects_definition_file": "/path/to/projects.csv",
    "known_species_list": "/path/to/known_species.csv",
    "scan_interval_seconds": 3600,
    "output_dir": "/path/to/routine-sequence-qc-collector/data"
}
```
## Outputs

Files are written to `output_dir`, which the routine sequence QC site serves as `data/`:

```
runs.json                                  # every collected run (see below)
run-qc/<run_id>_run_qc.json                # run summary: instrument type and run QC check
library-qc/<run_id>_library_qc.json
species-abundance/<run_id>_species_abundance.json
bracken-species-abundances/<run_id>/<library_id>_bracken_species_abundances.tsv
fastqc/<run_id>/<library_id>_R{1,2}_fastqc.html
multiqc/<run_id>_multiqc.html
```

`runs.json` is the list of runs the site offers. It is built from the run summaries in `run-qc/` at the start and end of every scan, so it lists every run that has been collected, not only the runs the current scan visits.

## Excluding runs

Runs listed in `excluded_runs_list` (one run ID per line; lines starting with `#` are ignored) are not scanned. Excluding a run that has already been collected doesn't remove it from the site: it stays in `runs.json`, with the QC check status it had when it was last scanned. This lets you exclude older runs to keep scans quick.

To remove a run from the site, delete its collected data:

```
python3 scripts/delete-run.py --run-id <run_id> --data-dir <output_dir>
```

It drops out of `runs.json` at the start of the next scan.

## Backfilling run summaries

Runs collected before run summaries were added have none, so they aren't listed in `runs.json` once they're excluded. To write summaries for them (from each run's analysis directory, ignoring the excluded runs list) and rebuild `runs.json`:

```
python3 scripts/backfill-run-summaries.py -c config.json --dry-run
python3 scripts/backfill-run-summaries.py -c config.json
```

Only runs whose library QC has already been collected get a summary. Existing summaries are left alone unless `--overwrite` is given.

## Species inference

Each library's inferred species is the most abundant non-human species in its top 5 Bracken species abundances, or, for a project with `fixed_genome_size` set in the projects definition file, the project's species. Its genome size (used to estimate depth of coverage) comes from the known species list.

Species are matched by NCBI taxonomy ID (`project_species_taxid`, `ncbi_taxonomy_id`, and the pipeline's `abundance_N_taxonomy_id` columns), so a species named differently in different places still matches. Runs analyzed before the pipeline reported taxonomy IDs (Aug 2023) are matched by name instead. The inferred species' taxonomy ID is written to library QC as `inferred_species_taxid`.

## Tests

```
python -m unittest discover -s tests
```
