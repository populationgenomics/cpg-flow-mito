#!/usr/bin/env python3

"""
Retrospectively register `mitoreport` analyses in Metamist for MitoReports that cpg-flow-mito made, so that
nf-mitoreport treats their SGs as done rather than analysing them again (and failing its pre-flight check on their
existing files). See docs/DESIGN.md, "Accepted gaps".

cpg-flow-mito wrote each SG's results where nf-mitoreport publishes its own (docs/DESIGN.md, "Outputs"), with exome/
after the bucket for exomes:
    gs://cpg-<dataset>-main-web/mito/mitoreport-<sg>/index.html    the MitoReport
    gs://cpg-<dataset>-main/mito/<sg>.mito.vcf.bgz                  the mito VCF
    gs://cpg-<dataset>-main/mito/<sg>.mito.cram                     the mito CRAM
and registered the report as a `web` analysis, and the mito CRAM as a `mito-cram` analysis, neither of which
nf-mitoreport reads. This script registers each SG's three files as nf-mitoreport does (main.nf, REGISTER_MITOREPORT):
the report as the primary output of a `mitoreport` analysis, with the mito VCF and mito CRAM as secondary files.
The old analyses are left as they are.

For each project, every active short-read SG of the requested sequencing types without a `mitoreport` analysis yet is
checked for its three files:
- all three exist: the analysis is created
- some exist, but not all: an error. Nothing is registered for the SG, and the script exits non-zero at the end,
  after registering the complete ones. nf-mitoreport would fail on such an SG too: finish or delete its files by hand
- none exist: cpg-flow-mito never reported on the SG, and it's skipped

cpg-flow-mito didn't record how each SG's contamination was estimated, so the analysis meta says `unknown`.

    create_mitoreport_analyses.py --dry-run mitoreport_dry_run.json
    create_mitoreport_analyses.py --projects rdnow acute-care --sequencing-types genome
"""

import argparse
import json
import logging
import sys
from dataclasses import asdict, dataclass, field

# a functools.cache decorated existence checker, running one query per directory
from cpg_utils.existence_checks import exists
from cpg_utils.metamist_registration import create_new
from metamist.apis import ProjectApi
from metamist.graphql import gql, query

ANALYSIS_TYPE = 'mitoreport'

logger = logging.getLogger(__name__)

SEQUENCING_TYPES = ('genome', 'exome')

# every active short-read SG of one type in a project, with its active mitoreport analyses
PROJECT_SGS_QUERY = """
query ProjectSgMitoreports($project: String!, $seq_type: String!) {
    project(name: $project) {
        sequencingGroups(type: {eq: $seq_type}, technology: {eq: "short-read"}, activeOnly: {eq: true}) {
            id
            analyses(type: {eq: "mitoreport"}, active: {eq: true}) {
                id
            }
        }
    }
}
"""


@dataclass
class MitoreportRecord:
    """One SG's mitoreport analysis: the report, and the secondary files found for it."""

    sg_id: str
    project: str
    sequencing_type: str
    report: str
    secondary: dict[str, str] = field(default_factory=dict)
    missing: list[str] = field(default_factory=list)  # files not found: the record can't be registered

    @property
    def meta(self) -> dict[str, str]:
        return {
            'sequencing_type': self.sequencing_type,
            'contamination': 'unknown',
            'source': 'create_mitoreport_analyses',
        }


def bucket(project: str, suffix: str = '') -> str:
    """
    One of a Metamist project's buckets, as main.nf's bucket(): cpg-<dataset>-main<suffix>, or
    cpg-<dataset>-test<suffix> for a <dataset>-test project. suffix is '' (main), '-analysis' or '-web'.
    """
    if project.endswith('-test'):
        return f'gs://cpg-{project}-test{suffix}'
    return f'gs://cpg-{project}-main{suffix}'


def expected_files(sg_id: str, project: str, sequencing_type: str) -> dict[str, str]:
    """
    An SG's report, keyed 'report', and its secondary files, keyed as nf-mitoreport registers them. Paths match
    cpg-flow-mito's expected_outputs and main.nf's parseRow and REGISTER_MITOREPORT.
    """
    mito = f'{"exome/" if sequencing_type == "exome" else ""}mito'
    main = f'{bucket(project)}/{mito}'
    return {
        'report': f'{bucket(project, "-web")}/{mito}/mitoreport-{sg_id}/index.html',
        'mito_vcf': f'{main}/{sg_id}.mito.vcf.bgz',
        'mito_cram': f'{main}/{sg_id}.mito.cram',
    }


def relevant_projects(projects: list[str], test_only: bool = False) -> list[str]:
    """The -test projects if test_only, else the rest."""
    return sorted(p for p in projects if p.endswith('-test') == test_only)


def find_records(project: str, sequencing_type: str) -> list[MitoreportRecord]:
    """A record for each SG in the project with no mitoreport analysis yet, and at least one of its files."""
    result = query(gql(PROJECT_SGS_QUERY), variables={'project': project, 'seq_type': sequencing_type})
    records = []
    for sg in result['project']['sequencingGroups']:
        sg_id = sg['id']
        if sg['analyses']:
            logger.debug(f'{project} {sg_id}: already has a {ANALYSIS_TYPE} analysis')
            continue

        files = expected_files(sg_id, project, sequencing_type)
        record = MitoreportRecord(sg_id=sg_id, project=project, sequencing_type=sequencing_type, report=files['report'])
        record.missing = [key for key, path in files.items() if not exists(path)]
        record.secondary = {key: path for key, path in files.items() if key != 'report' and key not in record.missing}

        if len(record.missing) == len(files):
            logger.debug(f'{project} {sg_id}: no MitoReport files, never reported on')
            continue
        records.append(record)
    return records


def register(record: MitoreportRecord) -> None:
    """Create the mitoreport analysis in Metamist. create_new fails if any file doesn't exist."""
    if record.missing:
        raise ValueError(f'{record.project} {record.sg_id}: refusing to register an incomplete MitoReport')
    create_new(
        project=record.project,
        output=record.report,
        analysis_type=ANALYSIS_TYPE,
        meta=record.meta,
        secondary=record.secondary,
        sgs=[record.sg_id],
    )


def main(projects: list[str], sequencing_types: list[str], dry_run: str | None) -> list[MitoreportRecord]:
    """
    Registers (or, for a dry run, writes out) every SG with all three files.
    Returns the SGs with only some, which are never registered.
    """
    records: list[MitoreportRecord] = []
    for project in projects:
        for sequencing_type in sequencing_types:
            found = find_records(project, sequencing_type)
            logger.info(f'{project} {sequencing_type}: {len(found)} SGs with unregistered MitoReport files')
            records.extend(found)

    complete = [r for r in records if not r.missing]
    incomplete = [r for r in records if r.missing]
    for record in incomplete:
        logger.error(
            f'{record.project} {record.sg_id} ({record.sequencing_type}): incomplete MitoReport, not registering. '
            f'Missing: {", ".join(record.missing)}',
        )
    logger.info(f'{len(complete)} {ANALYSIS_TYPE} analyses to create, {len(incomplete)} SGs with incomplete files')

    if dry_run:
        with open(dry_run, 'w') as handle:
            json.dump(
                {
                    'to_register': [asdict(r) | {'meta': r.meta} for r in complete],
                    'errors': [asdict(r) for r in incomplete],
                },
                handle,
                indent=2,
            )
        logger.info(f'Dry run: wrote {len(complete)} records and {len(incomplete)} errors to {dry_run}')
        return incomplete

    for record in complete:
        register(record)
        logger.info(f'Registered {ANALYSIS_TYPE} for {record.project} {record.sg_id}')
    return incomplete


def cli_main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        '--projects',
        nargs='+',
        help='Metamist projects to scan. Default: every project you can access (only -test ones with --test-only).',
    )
    parser.add_argument(
        '--sequencing-types',
        nargs='+',
        choices=SEQUENCING_TYPES,
        default=list(SEQUENCING_TYPES),
    )
    parser.add_argument('--test-only', action='store_true', help='Only scan -test projects, when --projects is unset')
    parser.add_argument(
        '--dry-run',
        metavar='JSON',
        help='Write the SGs and files found to this file, instead of creating analyses in Metamist.',
    )
    parser.add_argument('--verbose', action='store_true', help='Log every SG skipped, and why.')
    args = parser.parse_args()

    logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
    logger.setLevel(logging.DEBUG if args.verbose else logging.INFO)
    projects = args.projects or relevant_projects(ProjectApi().get_my_projects(), args.test_only)
    logger.info(f'Scanning {len(projects)} projects: {", ".join(projects)}')
    if incomplete := main(projects, args.sequencing_types, args.dry_run):
        sys.exit(f'{len(incomplete)} SGs have incomplete MitoReport files and were not registered, see the errors')


if __name__ == '__main__':
    cli_main()
