"""Software versions of a run, as nf-core reports them.

Used from the Snakefile's `software_versions` rule (run: block, host Python):

  collect()               for every nf-core process in config/versions.yaml whose
                          port rules are part of this run's DAG (and whose `when`
                          holds), run the module's version commands in the image
                          of that rule
  write_cutandrun_dump()  the local CUSTOM_DUMPSOFTWAREVERSIONS module of
                          nf-core/cutandrun 3.2.2 (scripts/dump_software_versions.py,
                          run in its multiqc 1.19 image): software_versions.yml,
                          local_versions.yml and the two MultiQC *_mqc.yml files

The Workflow section names Snakemake (and its version) where nf-core names
Nextflow.
"""

import platform
import re
import shutil
import subprocess
from collections import defaultdict
from textwrap import dedent

import yaml


def _run(img, cmd, cache):
    key = (img, cmd)
    if key not in cache:
        if img and shutil.which("apptainer"):
            argv = ["apptainer", "exec", img, "bash", "-c", cmd]
        elif img and shutil.which("singularity"):
            argv = ["singularity", "exec", img, "bash", "-c", cmd]
        else:
            argv = ["bash", "-c", cmd]
        try:
            res = subprocess.run(argv, capture_output=True, text=True, timeout=300)
            cache[key] = res.stdout.strip()
        except (OSError, subprocess.TimeoutExpired):
            cache[key] = ""
    return cache[key]


class _DagJob:
    def __init__(self, rule, wildcards, img):
        self.rule = type("Rule", (), {"name": rule})()
        self.wildcards_dict = wildcards
        self.container_img_path = img


def dag_jobs(workflow, files):
    """The jobs that made `files` and everything upstream of them.

    A `run:` job is executed by a separate Snakemake process whose
    workflow.dag holds only that job, so the jobs are traced through the
    metadata record Snakemake keeps for every output (producing rule and its
    inputs); wildcards come back from the rule's output patterns."""
    pers = workflow.persistence

    def read(path):
        """(rule, inputs) of the record of `path` (Snakemake 8: dict, 9: object)."""
        try:
            rec = pers._read_record(path)
        except TypeError:
            rec = pers.metadata(path)
        if not rec:
            return None, []
        if isinstance(rec, dict):
            return rec.get("rule"), rec.get("input") or []
        return rec.rule, rec.input or []

    seen, queue, jobs = set(), [str(f) for f in files], {}
    while queue:
        path = queue.pop()
        if path in seen:
            continue
        seen.add(path)
        rname, rinput = read(path)
        if not rname:
            continue  # a source file
        rule = workflow.get_rule(rname)
        wildcards = {k: str(v) for k, v in dict(rule.get_wildcards(path)).items()}
        key = (rname, tuple(sorted(wildcards.items())))
        if key not in jobs:
            img = rule.container_img
            jobs[key] = _DagJob(rname, wildcards, img if isinstance(img, str) else None)
        queue.extend(rinput)
    return list(jobs.values())


def collect(table_path, jobs, namespace, yaml_numbers=True):
    """{process: {tool: version}} for the processes this DAG runs.

    yaml_numbers: render file-style versions as nf-core's SnakeYAML round
    trip does (softwareVersionsToYAML); False keeps the strings
    (CUSTOM_DUMPSOFTWAREVERSIONS reads versions.yml with yaml.BaseLoader)."""
    with open(table_path) as fh:
        table = yaml.safe_load(fh) or {}
    by_rule = defaultdict(list)
    for job in jobs:
        by_rule[job.rule.name].append(job)
    cache = {}
    versions = {}
    for process, entry in table.items():
        matched = [j for name, js in by_rule.items() for j in js
                   if any(re.fullmatch(p, name) for p in entry["rules"])]
        if not matched and entry.get("downstream"):
            # runs after this rule (MultiQC): present when its `when` holds
            rule = namespace["workflow"].get_rule(entry["rules"][0])
            img = rule.container_img
            matched = [_DagJob(rule.name, {}, img if isinstance(img, str) else None)]
        if not matched:
            continue
        if entry.get("when"):
            def any_wc(name, *values, _jobs=matched):
                return any(str(j.wildcards_dict.get(name, "")) in values for j in _jobs)

            env = dict(namespace)
            env.update(jobs=matched, any_wc=any_wc)
            if not eval(entry["when"], env):  # noqa: S307 (expressions from config/versions.yaml)
                continue
        try:
            img = matched[0].container_img_path
        except Exception:  # noqa: BLE001 (no container deployment)
            img = None
        found = {tool: _run(img, cmd, cache) for tool, cmd in entry["tools"]}
        if entry.get("style", "file") == "topic":
            # topic channels: one (process, tool, version) tuple per tool, grouped sorted
            versions[process] = dict(sorted(found.items()))
        else:
            # versions.yml: SnakeYAML load + dumpAsMap keeps the module's order
            # and turns numeric-looking versions into numbers (1.20 -> 1.2)
            versions[process] = {tool: _yaml_scalar(v) if yaml_numbers else v for tool, v in found.items()}
    return versions


def _yaml_scalar(value):
    """A version string as SnakeYAML load + dump would print it."""
    try:
        parsed = yaml.safe_load(value)
    except yaml.YAMLError:
        return value
    if isinstance(parsed, bool) or parsed is None:
        return value
    if isinstance(parsed, (int, float)):
        return repr(parsed)
    return value


def _snakemake_version():
    try:
        import snakemake

        return snakemake.__version__
    except Exception:  # noqa: BLE001
        return "unknown"


def write_cutandrun_dump(versions, name, version, output, img, script):
    """ch_software_versions.unique().collectFile() -> CUSTOM_DUMPSOFTWAREVERSIONS.

    Each process becomes a versions.yml chunk as the module writes it; the dump
    script (nf-core template, Workflow section naming Snakemake) reads them with
    yaml.BaseLoader inside the module's image."""
    import os
    import tempfile

    chunks = "".join(f'"{p}":\n' + "".join(f"    {t}: {v}\n" for t, v in tools.items())
                     for p, tools in versions.items())
    workdir = tempfile.mkdtemp(prefix="dumpsoftwareversions_", dir=".")
    try:
        cat = os.path.join(workdir, "collect.yml")
        with open(cat, "w") as fh:
            fh.write(chunks)
        argv = ["apptainer" if shutil.which("apptainer") else "singularity", "exec", img,
                "python", "-", cat, workdir, name, version, _snakemake_version()]
        with open(script) as src:
            subprocess.run(argv, stdin=src, check=True, capture_output=True, text=True)
        for key, fname in (("yml", "software_versions.yml"), ("local", "local_versions.yml"),
                           ("mqc", "software_versions_mqc.yml"), ("mqc_unique", "software_versions_unique_mqc.yml")):
            shutil.move(os.path.join(workdir, fname), getattr(output, key))
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
