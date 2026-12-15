#!/usr/bin/env python3
"""
Write run summaries for runs that were collected before the collector
started writing them, then rebuild runs.json.

The collector builds runs.json from the summaries in <output_dir>/run-qc/.
Runs it collected before that, and that are now on the excluded runs list,
have no summary, so they aren't listed on the site. This script writes
one for each of them.

A run gets a summary if its library QC has been collected
(<output_dir>/library-qc/<run_id>_library_qc.json exists) and its
analysis directory still has a completed routine sequence QC output. The
excluded runs list is ignored on purpose: excluding a run only stops it
being scanned.

Existing summaries are left alone unless --overwrite is given. Use
--dry-run to see what would be written.

Run this with the same Python environment and config as the collector.
"""

import argparse
import logging
import os

import routine_sequence_qc_collector.config
import routine_sequence_qc_collector.core as core
import routine_sequence_qc_collector.instrument as instrument

from routine_sequence_qc_collector.logging_config import configure_logging

log = logging.getLogger(__name__)


def main(args):
    configure_logging(args.log_level)
    config = routine_sequence_qc_collector.config.load_config(args.config)
    core.create_output_dirs(config)

    counts = {
        'written': 0,
        'already_had_summary': 0,
        'not_collected': 0,
        'no_complete_output': 0,
    }
    run_ids = sorted(filter(instrument.matches_a_valid_run_id_regex,
                            os.listdir(config['analysis_by_run_dir'])))
    for run_id in run_ids:
        if os.path.exists(core.run_summary_path(config, run_id)) and not args.overwrite:
            counts['already_had_summary'] += 1
            continue

        library_qc_file = os.path.join(config['output_dir'], 'library-qc', run_id + '_library_qc.json')
        if not os.path.exists(library_qc_file):
            counts['not_collected'] += 1
            continue

        output_dir = core.find_latest_routine_sequence_qc_output(
            os.path.join(config['analysis_by_run_dir'], run_id))
        if output_dir is None:
            summary = None
        elif args.dry_run:
            summary = core.run_summary(run_id, output_dir)
        else:
            summary = core.write_run_summary(config, run_id, output_dir)
        if summary is None:
            log.warning({"event_type": "backfill_skipped_no_complete_output", "sequencing_run_id": run_id})
            counts['no_complete_output'] += 1
            continue

        counts['written'] += 1

    if not args.dry_run:
        core.write_runs_index(config)

    action = 'Would write' if args.dry_run else 'Wrote'
    print(f"{action} {counts['written']} run summaries. "
          f"Skipped: {counts['already_had_summary']} already had one, "
          f"{counts['not_collected']} not collected, "
          f"{counts['no_complete_output']} without a completed QC output.")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0].strip())
    parser.add_argument('-c', '--config', required=True)
    parser.add_argument('--overwrite', action='store_true',
                        help='Rewrite summaries that already exist')
    parser.add_argument('--dry-run', action='store_true',
                        help="Report what would be written, but don't write anything")
    parser.add_argument('--log-level')
    main(parser.parse_args())
