#!/usr/bin/env python

import argparse
import datetime
import logging
import os
import signal
import sys
import threading

import routine_sequence_qc_collector.config
import routine_sequence_qc_collector.core as core

from routine_sequence_qc_collector.logging_config import configure_logging

DEFAULT_SCAN_INTERVAL_SECONDS = 3600.0

LOG_LEVELS = ['DEBUG', 'INFO', 'WARNING', 'ERROR', 'CRITICAL']

log = logging.getLogger(__name__)


def install_signal_handlers() -> threading.Event:
    """
    Request a graceful shutdown on SIGINT (Ctrl-C) or SIGTERM.

    The first signal sets the returned event. The collector checks it between
    runs, and while sleeping between scans, so it never stops partway through
    collecting outputs for a run. Once a shutdown has been requested, the
    default handlers are restored, so a second signal stops the process
    immediately.

    :return: Event that is set when a shutdown has been requested.
    :rtype: threading.Event
    """
    stop = threading.Event()

    def request_shutdown(signum, frame):
        log.info({"event_type": "shutdown_requested", "signal": signal.Signals(signum).name})
        stop.set()
        signal.signal(signal.SIGINT, signal.default_int_handler)
        signal.signal(signal.SIGTERM, signal.SIG_DFL)

    signal.signal(signal.SIGINT, request_shutdown)
    signal.signal(signal.SIGTERM, request_shutdown)

    return stop


def reload_config(config_path: str, previous: dict[str, object]) -> dict[str, object]:
    """
    Reload the config file, and the files it refers to (excluded runs,
    projects, known species). If anything can't be loaded, log an error and
    keep using the last valid config.

    :param config_path: Path to the config file.
    :type config_path: str
    :param previous: The last config that was loaded successfully.
    :type previous: dict[str, object]
    :return: The newly-loaded config, or `previous` if loading failed.
    :rtype: dict[str, object]
    """
    try:
        config = routine_sequence_qc_collector.config.load_config(config_path)
    except Exception:
        log.exception({"event_type": "load_config_failed", "config_file": os.path.abspath(config_path)})
        return previous

    log.debug({"event_type": "config_loaded", "config_file": os.path.abspath(config_path)})

    return config


def get_scan_interval_seconds(config: dict[str, object]) -> float:
    """
    Get the scan interval from the config, falling back to the default if it
    is missing or not a number.

    :param config: Application config.
    :type config: dict[str, object]
    :return: Number of seconds to wait between scans.
    :rtype: float
    """
    try:
        return float(config.get('scan_interval_seconds', DEFAULT_SCAN_INTERVAL_SECONDS))
    except (TypeError, ValueError):
        log.warning({
            "event_type": "invalid_scan_interval",
            "scan_interval_seconds": config['scan_interval_seconds'],
            "default_scan_interval_seconds": DEFAULT_SCAN_INTERVAL_SECONDS,
        })
        return DEFAULT_SCAN_INTERVAL_SECONDS


def run_scan(config_path: str, config: dict[str, object], stop: threading.Event) -> dict[str, object]:
    """
    Run one complete scan: write the runs file, collect outputs for each
    analysis dir that is ready, then write the runs file again so that it
    includes any newly-collected runs.

    The runs file is built from the run summaries in the output dir, not from
    the runs this scan visits, so runs on the excluded runs list stay listed.
    Writing it before the scan picks up any runs deleted since the last scan.

    A failure while collecting outputs for one run is logged and the scan
    moves on to the next run. Any other failure propagates to the caller and
    ends this scan.

    :param config_path: Path to the config file, reloaded before each run.
    :type config_path: str
    :param config: Application config.
    :type config: dict[str, object]
    :param stop: Event that is set when a shutdown has been requested.
    :type stop: threading.Event
    :return: The most recently loaded config.
    :rtype: dict[str, object]
    """
    scan_start_timestamp = datetime.datetime.now()

    core.create_output_dirs(config)
    core.write_runs_index(config)

    for analysis_dir in core.scan(config):
        if stop.is_set():
            log.info({"event_type": "scan_interrupted"})
            break
        # core.scan yields None for directories that it skips.
        if analysis_dir is None:
            continue
        # Reload before each run so that changes to the config (eg. newly-
        # excluded runs) take effect without waiting for the next scan.
        config = reload_config(config_path, config)
        try:
            core.collect_outputs(config, analysis_dir)
        except Exception:
            log.exception({
                "event_type": "collect_outputs_failed",
                "sequencing_run_id": os.path.basename(analysis_dir['path']),
                "analysis_dir_path": analysis_dir['path'],
            })

    core.write_runs_index(config)

    scan_duration_seconds = (datetime.datetime.now() - scan_start_timestamp).total_seconds()
    log.info({"event_type": "scan_complete", "scan_duration_seconds": scan_duration_seconds})

    return config


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument('-c', '--config', required=True)
    parser.add_argument('--log-level', type=str.upper, choices=LOG_LEVELS, default='INFO')
    args = parser.parse_args()

    configure_logging(args.log_level)
    log.debug({"event_type": "debug_logging_enabled"})

    # If the config can't be loaded at startup, there's nothing useful we can do.
    try:
        config = routine_sequence_qc_collector.config.load_config(args.config)
    except Exception:
        log.critical({"event_type": "load_config_failed", "config_file": os.path.abspath(args.config)}, exc_info=True)
        return 1
    log.info({"event_type": "config_loaded", "config_file": os.path.abspath(args.config)})

    stop = install_signal_handlers()

    try:
        while not stop.is_set():
            try:
                config = run_scan(args.config, config, stop)
            except Exception:
                # Eg. the analysis or output dir is temporarily unavailable.
                # Log it and try again on the next scan.
                log.exception({"event_type": "scan_failed"})

            if stop.is_set():
                break
            scan_interval_seconds = get_scan_interval_seconds(config)
            next_scan_timestamp = datetime.datetime.now() + datetime.timedelta(seconds=scan_interval_seconds)
            log.info({"event_type": "waiting_for_next_scan", "timestamp_next_scan": next_scan_timestamp.isoformat()})

            # Returns early (True) if a shutdown is requested while we're waiting.
            if stop.wait(scan_interval_seconds):
                break
            config = reload_config(args.config, config)
    except KeyboardInterrupt:
        # A second Ctrl-C after a shutdown was already requested.
        log.warning({"event_type": "shutdown_forced"}, exc_info=True)
        return 130

    log.info({"event_type": "shutdown_complete"})

    return 0


if __name__ == '__main__':
    sys.exit(main())
