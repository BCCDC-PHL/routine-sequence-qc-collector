import collections
import csv
import glob
import json
import logging
import os
import re
import shutil

from typing import Iterator, Optional

import routine_sequence_qc_collector.parsers as parsers
import routine_sequence_qc_collector.instrument as instrument

log = logging.getLogger(__name__)

def create_output_dirs(config):
    """
    Create output directories if they don't exist.

    :param config: Application config.
    :type config: dict[str, object]
    :return: None
    :rtype: None
    """
    base_outdir = config['output_dir']
    output_dirs = [
        base_outdir,
        os.path.join(base_outdir, 'multiqc'),
        os.path.join(base_outdir, 'fastqc'),
        os.path.join(base_outdir, 'library-qc'),
        os.path.join(base_outdir, 'species-abundance'),
        os.path.join(base_outdir, 'bracken-species-abundances'),
        os.path.join(base_outdir, RUN_SUMMARIES_SUBDIR),
    ]
    for output_dir in output_dirs:
        if not os.path.exists(output_dir):
            os.makedirs(output_dir)    


def find_latest_routine_sequence_qc_output(analysis_dir):
    """
    Find the latest routine sequence QC output directory, for a given run's analysis directory.

    :param analysis_dir: Analysis directory.
    :type analysis_dir: str
    :return: Path to latest routine sequence QC output directory.
    :rtype: str
    """
    routine_sequence_qc_output_dir_glob = "routine-sequence-qc-v*-output"
    routine_sequence_qc_output_dirs = glob.glob(os.path.join(analysis_dir, routine_sequence_qc_output_dir_glob))
    latest_routine_sequence_qc_output_dir = None
    if len(routine_sequence_qc_output_dirs) > 0:
        latest_routine_sequence_qc_output_dir = os.path.abspath(routine_sequence_qc_output_dirs[-1])

    return latest_routine_sequence_qc_output_dir


def find_analysis_dirs(config, check_complete=True):
    """
    Find all analysis directories.

    :param config: Application config.
    :type config: dict[str, object]
    :param check_complete: Check if analysis is complete.
    :type check_complete: bool
    :return: Analysis directory.
    :rtype: Iterator[Optional[dict[str, str]]]
    """
    analysis_by_run_dir = config['analysis_by_run_dir']
    subdirs = os.scandir(analysis_by_run_dir)
    
    for subdir in subdirs:
        run_id = subdir.name
        instrument_type = instrument.determine_instrument_type(run_id)
        not_excluded = run_id not in config['excluded_runs']
        ready_to_collect = False
        if check_complete:
            latest_routine_sequence_qc_output = find_latest_routine_sequence_qc_output(subdir)
            if latest_routine_sequence_qc_output is not None and os.path.exists(latest_routine_sequence_qc_output):
                routine_sequence_qc_analysis_complete = os.path.exists(os.path.join(latest_routine_sequence_qc_output, 'pipeline_complete.json'))
                ready_to_collect = routine_sequence_qc_analysis_complete
        else:
            ready_to_collect = True

        conditions_checked = {
            "is_directory": subdir.is_dir(),
            "supported_run_id_format": instrument_type != "unknown",
            "not_excluded": not_excluded,
            "ready_to_collect": ready_to_collect,
        }
        conditions_met = list(conditions_checked.values())

        analysis_directory_path = os.path.abspath(subdir.path)
        analysis_dir = {
            "path": analysis_directory_path,
            "instrument_type": instrument_type,
        }
        if all(conditions_met):
            log.info({
                "event_type": "analysis_directory_found",
                "sequencing_run_id": run_id,
                "analysis_directory_path": analysis_directory_path
            })

            yield analysis_dir
        else:
            log.debug({
                "event_type": "directory_skipped",
                "analysis_directory_path": os.path.abspath(subdir.path),
                "conditions_checked": conditions_checked
            })
            yield None

            
# Run summaries and the runs index
#
# Each collected run gets a small summary file in output_dir/run-qc/, and
# runs.json (the list of runs the site offers) is built from those files.
# So a run stays listed once it has been collected, even if it's later
# added to the excluded runs list to stop it being scanned again. To take
# a run off the site, delete its collected data (scripts/delete-run.py).

RUN_SUMMARIES_SUBDIR = 'run-qc'
RUN_SUMMARY_SUFFIX = '_run_qc.json'


def run_summary(run_id: str, routine_sequence_qc_output_dir: str) -> Optional[dict]:
    """
    Build a run's entry for runs.json from its routine sequence QC output.

    :param run_id: Sequencing run ID.
    :type run_id: str
    :param routine_sequence_qc_output_dir: The run's latest routine sequence QC output directory.
    :type routine_sequence_qc_output_dir: str
    :return: Run summary, or None if the pipeline hasn't completed. Keys: ['run_id', 'instrument_type', 'run_qc_check']
    :rtype: Optional[dict[str, object]]
    """
    if not os.path.exists(os.path.join(routine_sequence_qc_output_dir, 'pipeline_complete.json')):
        return None

    qc_check_info = {}
    qc_check_complete_file = os.path.join(routine_sequence_qc_output_dir, 'qc_check_complete.json')
    if os.path.exists(qc_check_complete_file):
        try:
            with open(qc_check_complete_file, 'r') as f:
                qc_check_info = json.load(f)
        except json.decoder.JSONDecodeError as e:
            log.error({"event_type": "parse_qc_check_failed", "sequencing_run_id": run_id, "qc_check_file": qc_check_complete_file, "error": str(e)})

    return {
        'run_id': run_id,
        'instrument_type': instrument.determine_instrument_type(run_id),
        'run_qc_check': {
            'checked_metrics': qc_check_info.get('checked_metrics', []),
            'overall_qc_pass_fail': qc_check_info.get('overall_pass_fail', None),
        }
    }


def run_summary_path(config: dict[str, object], run_id: str) -> str:
    """
    Path of the summary file for a run.
    """
    return os.path.join(config['output_dir'], RUN_SUMMARIES_SUBDIR, run_id + RUN_SUMMARY_SUFFIX)


def write_json_atomically(path: str, data) -> None:
    """
    Write `data` as JSON to `path`, so that readers (e.g. the web server)
    see either the old file or the new one, never a partial write.
    """
    tmp_path = path + '.tmp'
    with open(tmp_path, 'w') as f:
        json.dump(data, f, indent=2)
    os.replace(tmp_path, path)


def write_run_summary(config: dict[str, object], run_id: str, routine_sequence_qc_output_dir: str) -> Optional[dict]:
    """
    Write (or rewrite) the summary file for a run.

    :return: The summary written, or None if the pipeline hasn't completed.
    :rtype: Optional[dict[str, object]]
    """
    summary = run_summary(run_id, routine_sequence_qc_output_dir)
    if summary is None:
        return None
    path = run_summary_path(config, run_id)
    write_json_atomically(path, summary)
    log.debug({"event_type": "write_run_summary_complete", "sequencing_run_id": run_id, "dst_file": path})

    return summary


def read_run_summaries(config: dict[str, object]) -> list[dict]:
    """
    Read every run summary in the output dir, sorted by run ID.
    Unreadable files are logged and skipped.

    :param config: Application config.
    :type config: dict[str, object]
    :return: Run summaries.
    :rtype: list[dict[str, object]]
    """
    summaries_dir = os.path.join(config['output_dir'], RUN_SUMMARIES_SUBDIR)
    runs = []
    for filename in sorted(os.listdir(summaries_dir)):
        if not filename.endswith(RUN_SUMMARY_SUFFIX):
            continue
        path = os.path.join(summaries_dir, filename)
        try:
            with open(path, 'r') as f:
                runs.append(json.load(f))
        except (OSError, json.decoder.JSONDecodeError) as e:
            log.error({"event_type": "read_run_summary_failed", "run_summary_file": path, "error": str(e)})

    return runs


def write_runs_index(config: dict[str, object]) -> str:
    """
    Write runs.json: every collected run, built from the run summaries.

    :param config: Application config.
    :type config: dict[str, object]
    :return: Path of the runs file.
    :rtype: str
    """
    runs = read_run_summaries(config)
    runs_output_file = os.path.join(config['output_dir'], 'runs.json')
    write_json_atomically(runs_output_file, runs)
    log.info({"event_type": "write_runs_file_complete", "runs_file": runs_output_file, "num_runs": len(runs)})

    return runs_output_file


def scan(config: dict[str, object]) -> Iterator[Optional[dict[str, str]]]:
    """
    Scanning involves looking for all existing runs and...

    :param config: Application config.
    :type config: dict[str, object]
    :return: A run directory to analyze, or None
    :rtype: Iterator[Optional[dict[str, object]]]
    """
    log.info({"event_type": "scan_start"})
    for analysis_dir in find_analysis_dirs(config):    
        yield analysis_dir


# Species
#
# Species are identified by NCBI taxonomy ID where one is available, and by
# name otherwise. Names can differ between taxonomy database versions (and
# between our config files and Kraken/Bracken's names), but taxonomy IDs
# don't. The pipeline's top-N abundance files have included taxonomy IDs
# since routine-sequence-qc v0.4.x (Aug 2023); runs analyzed before then
# only have names.
#
# A species is a dict: {'name': str or None, 'taxid': str or None}.

HUMAN = {'name': 'Homo sapiens', 'taxid': '9606'}

ABUNDANCE_RANKS = range(1, 6)


def normalize_taxid(taxid) -> Optional[str]:
    """
    Taxonomy IDs as strings (they're read from CSV files and JSON), or None
    if missing.
    """
    if taxid is None:
        return None
    taxid = str(taxid).strip()
    return taxid if taxid != '' else None


def same_species(a: dict, b: dict) -> bool:
    """
    True if `a` and `b` are the same species: by taxonomy ID if both have
    one, otherwise by name.
    """
    if a.get('taxid') and b.get('taxid'):
        return a['taxid'] == b['taxid']
    return a.get('name') is not None and a.get('name') == b.get('name')


def top_species(species_abundance: dict) -> list[dict]:
    """
    The species in a library's top-N abundances, most abundant first, each
    with its fraction of total reads. Ranks with no species, or no
    abundance, are left out.

    :param species_abundance: One library's species abundance record. Keys: ['abundance_1_name', 'abundance_1_taxonomy_id', 'abundance_1_fraction_total_reads', ...]
    :type species_abundance: dict[str, object]
    :return: Species. Keys: ['name', 'taxid', 'fraction_total_reads']
    :rtype: list[dict[str, object]]
    """
    species = []
    for n in ABUNDANCE_RANKS:
        prefix = 'abundance_' + str(n) + '_'
        name = species_abundance.get(prefix + 'name')
        taxid = normalize_taxid(species_abundance.get(prefix + 'taxonomy_id'))
        fraction = species_abundance.get(prefix + 'fraction_total_reads')
        if (name or taxid) and isinstance(fraction, (int, float)):
            species.append({'name': name, 'taxid': taxid, 'fraction_total_reads': fraction})

    return species


def lookup_known_species(config: dict[str, object], species: dict) -> Optional[dict]:
    """
    Find a species in the known species list, by taxonomy ID if it has one,
    otherwise by name. (The list is keyed by both.)
    """
    known_species = config.get('known_species', {})
    if species.get('taxid') and species['taxid'] in known_species:
        return known_species[species['taxid']]
    if not species.get('taxid') and species.get('name') in known_species:
        return known_species[species['name']]
    return None


def infer_species(config: dict[str, object], species_abundance: dict, project_id: str) -> Optional[dict]:
    """
    Infer the species sequenced in a library.

    For a project with a fixed genome size, it's the project's species.
    Otherwise it's the most abundant non-human species in the library.

    :param config: Application config.
    :type config: dict[str, object]
    :param species_abundance: The library's species abundance record.
    :type species_abundance: dict[str, object]
    :param project_id: The library's project ID.
    :type project_id: str
    :return: Inferred species, or None if it can't be inferred. Keys: ['name', 'taxid']
    :rtype: Optional[dict[str, str]]
    """
    project = config.get('projects', {}).get(project_id)
    if project and project.get('fixed_genome_size'):
        species = {
            'name': project.get('project_species_name'),
            'taxid': normalize_taxid(project.get('project_species_taxid')),
        }
        if not (species['name'] or species['taxid']):
            return None
        if species['name'] is None:
            species['name'] = (lookup_known_species(config, species) or {}).get('species_name')
        return species

    candidates = [
        s for s in top_species(species_abundance)
        if s['fraction_total_reads'] > 0 and not same_species(s, HUMAN)
    ]
    if not candidates:
        return None
    most_abundant = max(candidates, key=lambda s: s['fraction_total_reads'])

    return {'name': most_abundant['name'], 'taxid': most_abundant['taxid']}


def get_percent_reads_by_species(species_abundance: dict, species: dict) -> Optional[float]:
    """
    Percentage of a library's reads assigned to `species`, or None if it
    isn't among the library's top-N abundances.
    """
    for s in top_species(species_abundance):
        if same_species(s, species):
            return 100 * s['fraction_total_reads']

    return None
    
    
def collect_outputs(config: dict[str, object], analysis_dir: Optional[dict[str, str]]):
    """
    Collect all routine sequence QC outputs for a specific analysis dir.

    :param config: Application config.
    :type config: dict[str, object]
    :param analysis_dir: Analysis dir. Keys: ['path', 'instrument_type']
    :type analysis_dir: dict[str, str]
    :return: None
    :rtype: None
    """
    if not analysis_dir:
        log.debug({"event_type": "collect_outputs_failed", "analysis_dir": analysis_dir})
        return None

    run_id = os.path.basename(analysis_dir['path'])
    log.info({"event_type": "collect_outputs_start", "sequencing_run_id": run_id, "analysis_dir_path": analysis_dir['path']})

    latest_routine_sequence_qc_output_path = find_latest_routine_sequence_qc_output(analysis_dir['path'])

    if not latest_routine_sequence_qc_output_path:
        log.error({'event_type': 'find_routine_sequence_qc_outdir_failed', 'sequencing_run_id': run_id})
        return None

    # Rewritten on every scan, so a re-done QC check shows up on the site.
    write_run_summary(config, run_id, latest_routine_sequence_qc_output_path)

    parsed_samplesheet_src_file = os.path.join(latest_routine_sequence_qc_output_path, 'parse_sample_sheet', 'sample_sheet.json')
    # If we can't find the parsed SampleSheet then we don't have a
    # Simple way to get Sample IDs and Project IDs. 
    if not os.path.exists(parsed_samplesheet_src_file):
        log.error({'event_type': 'find_parsed_samplesheet_failed', 'sequencing_run_id': run_id, 'parsed_samplesheet_path': parsed_samplesheet_src_file})
        return None

    libraries_by_library_id = {}
    with open(parsed_samplesheet_src_file, 'r') as f:
        samplesheet = json.load(f)
        if analysis_dir['instrument_type'] == 'miseq':
            samplesheet_key = 'data'
        elif analysis_dir['instrument_type'] in set(['nextseq', 'i100']):
            if 'cloud_data' in samplesheet:
                samplesheet_key = 'cloud_data'
            else:
                samplesheet_key = 'bclconvert_data'
        else:
            log.error({'event_type': 'find_parsed_samplesheet_failed', 'sequencing_run_id': run_id, 'parsed_samplesheet_path': parsed_samplesheet_src_file})
            return None

        for sample in samplesheet[samplesheet_key]:
            if 'sample_id' in sample and re.match("S\\d{1,4}$", sample['sample_id']):
                if 'sample_name' in sample:
                    library_id = sample['sample_name'].strip().replace('_', '-').replace('.', '-')
            else:
                library_id = sample['sample_id'].strip().replace('_', '-').replace('.', '-')
            if 'project_name' in sample:
                samplesheet_project_id = sample['project_name']
            elif 'sample_project' in sample:
                samplesheet_project_id = sample['sample_project']
            else:
                samplesheet_project_id = ""

            library = {
                'library_id': library_id,
                'samplesheet_project_id': samplesheet_project_id,
            }

            if samplesheet_project_id in config['projects']:
                project = config['projects'][samplesheet_project_id]
                if 'translated_project_id' in project and project['translated_project_id'] != '':
                    translated_project_id = project['translated_project_id']
                    library['translated_project_id'] = translated_project_id

            if 'translated_project_id' in library:
                library['project_id'] = library['translated_project_id']
            else:
                library['project_id'] = library['samplesheet_project_id']

            # This gets pretty verbose, even for debugging.
            # Un-comment during development if needed
            # log.debug({
            #     'event_type': 'library_parsed_from_samplesheet',
            #     'parsed_samplesheet_path': parsed_samplesheet_src_file,
            #     'sequencing_run_id': run_id,
            #     'library_id': library_id,
            #     'project_id': project_id,
            # })

            libraries_by_library_id[library_id] = library

    # species-abundance
    species_abundance_by_library_id = {library_id: {'library_id': library_id, 'project_id': libraries_by_library_id[library_id]['project_id']} for library_id in libraries_by_library_id.keys()}
    species_abundance_dst_file = os.path.join(config['output_dir'], "species-abundance", run_id + "_species_abundance.json")
    if os.path.exists(species_abundance_dst_file):
        # Already collected: read it back, so that library QC (if it still
        # needs collecting) infers species from the real abundances.
        try:
            with open(species_abundance_dst_file, 'r') as f:
                for record in json.load(f):
                    if record.get('library_id') in species_abundance_by_library_id:
                        species_abundance_by_library_id[record['library_id']].update(record)
        except (OSError, json.decoder.JSONDecodeError, AttributeError, TypeError) as e:
            log.error({'event_type': 'read_species_abundance_failed', 'sequencing_run_id': run_id, 'species_abundance_file': species_abundance_dst_file, 'error': str(e)})
    else:
        species_abundance_src_file = os.path.join(latest_routine_sequence_qc_output_path, 'abundance_top_n', 'top_5_abundances_species.csv')
        if os.path.exists(species_abundance_src_file):
            with open(species_abundance_src_file, 'r') as f:
                reader = csv.DictReader(f, dialect='unix')
                for row in reader:
                    library_id = row['sample_id']
                    if library_id in species_abundance_by_library_id:
                        for n in range(1, 6):
                            species_name = None
                            species_name_key = 'abundance_' + str(n) + '_name'
                            fraction_total_reads = None
                            fraction_total_reads_key = 'abundance_' + str(n) + '_fraction_total_reads'
                            species_name = row.get(species_name_key, None)
                            species_abundance_by_library_id[library_id][species_name_key] = species_name
                            # Taxonomy IDs are missing from runs analyzed
                            # before Aug 2023 (see `infer_species`).
                            taxonomy_id_key = 'abundance_' + str(n) + '_taxonomy_id'
                            if taxonomy_id_key in row:
                                species_abundance_by_library_id[library_id][taxonomy_id_key] = normalize_taxid(row[taxonomy_id_key])
                            try:
                                fraction_total_reads = float(row.get(fraction_total_reads_key, None))
                            except (TypeError, ValueError) as e:
                                log.error({'event_type': 'collect_species_abundance_metric_failed', 'metric': fraction_total_reads_key, 'sequencing_run_id': run_id, 'library_id': library_id})
                            species_abundance_by_library_id[library_id][fraction_total_reads_key] = fraction_total_reads

        with open(species_abundance_dst_file, 'w') as f:
            json.dump(list(species_abundance_by_library_id.values()), f, indent=2)

        log.info({
            "event_type": "write_species_abundance_complete",
            "run_id": run_id,
            "dst_file": species_abundance_dst_file
        })

    if not os.path.exists(os.path.join(config['output_dir'], "bracken-species-abundances", run_id)):
        os.makedirs(os.path.join(config['output_dir'], "bracken-species-abundances", run_id))
        
    for library_id in libraries_by_library_id.keys():
        bracken_abundances_dst_file = os.path.join(config['output_dir'], "bracken-species-abundances", run_id, library_id + "_bracken_species_abundances.tsv")
        if not os.path.exists(bracken_abundances_dst_file):
            bracken_abundances_src_file = os.path.join(latest_routine_sequence_qc_output_path, 'bracken', library_id + '_Species_bracken_abundances_adjusted.tsv')
            if os.path.exists(bracken_abundances_src_file):
                shutil.copyfile(bracken_abundances_src_file, bracken_abundances_dst_file)
                log.debug({
                    "event_type": "copy_bracken_abundances_complete",
                    "run_id": run_id,
                    "src_file": bracken_abundances_src_file,
                    "dst_file": bracken_abundances_dst_file
                })

    # library-qc
    library_qc_dst_file = os.path.join(config['output_dir'], "library-qc", run_id + "_library_qc.json")
    if not os.path.exists(library_qc_dst_file):
        basic_qc_stats_src_file = os.path.join(latest_routine_sequence_qc_output_path, 'basic_qc_stats', 'basic_qc_stats.csv')
        if os.path.exists(basic_qc_stats_src_file):
            with open(basic_qc_stats_src_file, 'r') as f:
                reader = csv.DictReader(f, dialect='unix')
                for row in reader:
                    library_id = row['sample_id']
                    if library_id in libraries_by_library_id:
                        project_id = libraries_by_library_id[library_id]['project_id']
                        total_bases = None
                        percent_bases_above_q30 = None
                        inferred_species = None
                        inferred_species = infer_species(config, species_abundance_by_library_id[library_id], project_id)
                        if inferred_species is not None:
                            log.debug({'event_type': 'library_species_inferred', 'sequencing_run_id': run_id, 'library_id': library_id, 'inferred_species': inferred_species})
                            libraries_by_library_id[library_id]['inferred_species_name'] = inferred_species['name']
                            libraries_by_library_id[library_id]['inferred_species_taxid'] = inferred_species['taxid']
                            percent_inferred_species = get_percent_reads_by_species(species_abundance_by_library_id[library_id], inferred_species)
                            if percent_inferred_species is None:
                                log.error({"event_type": "collect_library_qc_metric_failed", "metric": "inferred_species_percent", 'library_id': library_id, 'inferred_species': inferred_species})
                            libraries_by_library_id[library_id]['inferred_species_percent'] = percent_inferred_species
                            known_species = lookup_known_species(config, inferred_species)
                            if known_species is not None and known_species.get('genome_size_mb') is not None:
                                libraries_by_library_id[library_id]['inferred_species_genome_size_mb'] = known_species['genome_size_mb']
                        else:
                            log.debug({'event_type': 'library_species_inference_failed', 'sequencing_run_id': run_id, 'library_id': library_id, 'inferred_species': inferred_species})
                        try:
                            total_bases = int(row.get('total_bases', None))
                        except ValueError as e:
                            log.error({'event_type': 'collect_library_qc_metric_failed', 'metric': 'total_bases', 'sequencing_run_id': run_id, 'library_id': library_id})
                        libraries_by_library_id[library_id]['total_bases'] = total_bases
                        if all(k in libraries_by_library_id[library_id] for k in ['total_bases', 'inferred_species_genome_size_mb', 'inferred_species_percent']):
                            total_bases = libraries_by_library_id[library_id]['total_bases']
                            genome_size = libraries_by_library_id[library_id]['inferred_species_genome_size_mb'] * 1000000
                            species_percent = libraries_by_library_id[library_id]['inferred_species_percent']
                            if all([total_bases, genome_size, species_percent]):
                                libraries_by_library_id[library_id]['inferred_species_estimated_depth'] = (total_bases * (species_percent / 100)) / genome_size
                        try:
                            percent_bases_above_q30 = float(row.get('percent_bases_above_q30', None))
                        except ValueError as e:
                            log.error({'event_type': 'collect_library_qc_metric_failed', 'metric': 'percent_bases_above_q30', 'sequencing_run_id': run_id, 'library_id': library_id})
                        libraries_by_library_id[library_id]['percent_bases_above_q30'] = percent_bases_above_q30

        with open(library_qc_dst_file, 'w') as f:
            json.dump(list(libraries_by_library_id.values()), f, indent=2)

        log.info({
            "event_type": "write_library_qc_complete",
            "run_id": run_id,
            "dst_file": library_qc_dst_file
        })

    if not os.path.exists(os.path.join(config['output_dir'], "fastqc", run_id)):
        os.makedirs(os.path.join(config['output_dir'], "fastqc", run_id))

    for library_id in libraries_by_library_id.keys():
        # fastqc
        for read_type in ['R1', 'R2']:
            fastqc_src_file = os.path.join(latest_routine_sequence_qc_output_path, 'fastqc', '_'.join([library_id, read_type, 'fastqc']), 'fastqc_report.html')
            fastqc_dst_file = os.path.join(config['output_dir'], "fastqc", run_id, '_'.join([library_id, read_type, 'fastqc.html']))
            if not os.path.exists(fastqc_src_file):
                log.warning({
                    "event_type": "copy_fastqc_failed",
                    "run_id": run_id,
                    "src_file": fastqc_src_file,
                    "dst_file": fastqc_dst_file,
                })
            if os.path.exists(fastqc_src_file) and not os.path.exists(fastqc_dst_file):
                shutil.copyfile(fastqc_src_file, fastqc_dst_file)
                log.debug({
                    "event_type": "copy_fastqc_complete",
                    "run_id": run_id,
                    "src_file": fastqc_src_file,
                    "dst_file": fastqc_dst_file
                })

    # multiqc
    multiqc_src_file = os.path.join(latest_routine_sequence_qc_output_path, 'multiqc', 'multiqc_report.html')
    multiqc_dst_file = os.path.join(config['output_dir'], "multiqc", run_id + "_multiqc.html")
    if not os.path.exists(multiqc_src_file):
        log.warning({
            "event_type": "copy_multiqc_failed",
            "run_id": run_id,
            "src_file": multiqc_src_file,
            "dst_file": multiqc_dst_file
        })
    if os.path.exists(multiqc_src_file) and not os.path.exists(multiqc_dst_file):
        shutil.copyfile(multiqc_src_file, multiqc_dst_file)
        log.info({
            "event_type": "copy_multiqc_complete",
            "run_id": run_id,
            "src_file": multiqc_src_file,
            "dst_file": multiqc_dst_file
        })


    log.info({"event_type": "collect_outputs_complete", "sequencing_run_id": run_id, "analysis_dir_path": analysis_dir['path']})
