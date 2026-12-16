"""bin/create_mitoreport_analyses.py: Metamist responses and bucket contents -> mitoreport analyses. The query is
validated against the schema bundled with the metamist client; responses are hand-built dicts, and the existence
check and registration are patched, so neither Metamist nor storage is contacted."""

import json

import pytest

from cpg_flow_mito.scripts import create_mitoreport_analyses as cma
from metamist.graphql import gql, validate

REPORT = 'gs://cpg-ds-main-web/mito/mitoreport-{sg}/index.html'
VCF = 'gs://cpg-ds-main/mito/{sg}.mito.vcf.bgz'
CRAM = 'gs://cpg-ds-main/mito/{sg}.mito.cram'


def files(sg_id: str) -> set[str]:
    return {template.format(sg=sg_id) for template in (REPORT, VCF, CRAM)}


@pytest.fixture
def present(monkeypatch) -> set[str]:
    """Paths the patched existence check reports as present."""
    found: set[str] = set()
    monkeypatch.setattr(cma, 'exists', lambda path: path in found)
    return found


@pytest.fixture
def registered(monkeypatch) -> list[dict]:
    """Every create_new call."""
    calls: list[dict] = []
    monkeypatch.setattr(cma, 'create_new', lambda **kwargs: calls.append(kwargs))
    return calls


@pytest.fixture
def project_sgs(monkeypatch) -> dict[tuple[str, str], list[dict]]:
    """The SGs the patched query returns, by (project, sequencing type)."""
    sgs: dict[tuple[str, str], list[dict]] = {}

    def fake_query(_query, variables: dict) -> dict:
        return {'project': {'sequencingGroups': sgs.get((variables['project'], variables['seq_type']), [])}}

    monkeypatch.setattr(cma, 'query', fake_query)
    return sgs


def sg(sg_id: str, *analysis_ids: int) -> dict:
    return {'id': sg_id, 'analyses': [{'id': i} for i in analysis_ids]}


def test_query_matches_metamist_schema():
    assert validate(gql(cma.PROJECT_SGS_QUERY), use_local_schema=True)


@pytest.mark.parametrize(
    ('project', 'sequencing_type', 'expected'),
    [
        (
            'ds',
            'genome',
            {
                'report': 'gs://cpg-ds-main-web/mito/mitoreport-CPG1/index.html',
                'mito_vcf': 'gs://cpg-ds-main/mito/CPG1.mito.vcf.bgz',
                'mito_cram': 'gs://cpg-ds-main/mito/CPG1.mito.cram',
            },
        ),
        (
            'ds-test',
            'exome',
            {
                'report': 'gs://cpg-ds-test-web/exome/mito/mitoreport-CPG1/index.html',
                'mito_vcf': 'gs://cpg-ds-test/exome/mito/CPG1.mito.vcf.bgz',
                'mito_cram': 'gs://cpg-ds-test/exome/mito/CPG1.mito.cram',
            },
        ),
    ],
)
def test_expected_files_follow_the_pipeline_layout(project, sequencing_type, expected):
    assert cma.expected_files('CPG1', project, sequencing_type) == expected


def test_relevant_projects_splits_test_projects():
    projects = ['b', 'a-test', 'a', 'test-ds']
    assert cma.relevant_projects(projects) == ['a', 'b', 'test-ds']
    assert cma.relevant_projects(projects, test_only=True) == ['a-test']


def test_complete_sgs_are_registered_as_the_pipeline_does(present, registered, project_sgs):
    project_sgs['ds', 'genome'] = [sg('CPG1'), sg('CPG2')]
    present |= files('CPG1') | files('CPG2')

    assert cma.main(['ds'], ['genome'], dry_run=None) == []
    assert registered[0] == {
        'project': 'ds',
        'output': REPORT.format(sg='CPG1'),
        'analysis_type': 'mitoreport',
        'meta': {'sequencing_type': 'genome', 'contamination': 'unknown', 'source': 'create_mitoreport_analyses'},
        'secondary': {'mito_vcf': VCF.format(sg='CPG1'), 'mito_cram': CRAM.format(sg='CPG1')},
        'sgs': ['CPG1'],
    }
    assert [call['sgs'] for call in registered] == [['CPG1'], ['CPG2']]


def test_registered_and_unreported_sgs_are_skipped(present, registered, project_sgs):
    project_sgs['ds', 'genome'] = [sg('CPG1', 7), sg('CPG2')]
    present |= files('CPG1')  # CPG1 is already registered, CPG2 has no files

    assert cma.main(['ds'], ['genome'], dry_run=None) == []
    assert registered == []


@pytest.mark.parametrize('lost', [REPORT, VCF, CRAM])
def test_an_incomplete_sg_is_reported_and_not_registered(present, registered, project_sgs, lost):
    project_sgs['ds', 'genome'] = [sg('CPG1'), sg('CPG2')]
    present |= (files('CPG1') - {lost.format(sg='CPG1')}) | files('CPG2')

    incomplete = cma.main(['ds'], ['genome'], dry_run=None)
    assert [r.sg_id for r in incomplete] == ['CPG1']
    assert len(incomplete[0].missing) == 1
    assert [call['sgs'] for call in registered] == [['CPG2']]  # the complete one still is


def test_register_refuses_an_incomplete_record(registered):
    record = cma.MitoreportRecord('CPG1', 'ds', 'genome', REPORT.format(sg='CPG1'), missing=['mito_vcf'])
    with pytest.raises(ValueError, match='incomplete'):
        cma.register(record)
    assert registered == []


def test_dry_run_writes_records_and_registers_nothing(present, registered, project_sgs, tmp_path):
    project_sgs['ds', 'genome'] = [sg('CPG1')]
    project_sgs['ds', 'exome'] = [sg('CPG2')]
    present |= files('CPG1') | {'gs://cpg-ds-main-web/exome/mito/mitoreport-CPG2/index.html'}
    out = tmp_path / 'dry.json'

    assert [r.sg_id for r in cma.main(['ds'], ['genome', 'exome'], dry_run=str(out))] == ['CPG2']
    assert registered == []
    written = json.loads(out.read_text())
    assert [(r['sg_id'], r['meta']['sequencing_type']) for r in written['to_register']] == [('CPG1', 'genome')]
    assert [(r['sg_id'], r['missing']) for r in written['errors']] == [('CPG2', ['mito_vcf', 'mito_cram'])]
