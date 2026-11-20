#!/usr/bin/env python
"""CUSTOM_DUMPSOFTWAREVERSIONS of nf-core/cutandrun 3.2.2
(modules/local/custom_dumpsoftwareversions.nf), with the Workflow section
naming Snakemake instead of Nextflow.

usage: python dump_software_versions.py <versions.yml> <outdir> <name> <version> <snakemake_version>
"""
import os
import platform
import sys
from textwrap import dedent

import yaml


def _make_versions_html(versions):
    html = [
        dedent(
            """\\
            <style>
            #nf-core-versions tbody:nth-child(even) {
                background-color: #f2f2f2;
            }
            </style>
            <table class="table" style="width:100%" id="nf-core-versions">
                <thead>
                    <tr>
                        <th> Process Name </th>
                        <th> Software </th>
                        <th> Version  </th>
                    </tr>
                </thead>
            """
        )
    ]
    for process, tmp_versions in sorted(versions.items()):
        html.append("<tbody>")
        for i, (tool, version) in enumerate(sorted(tmp_versions.items())):
            html.append(
                dedent(
                    f"""\\
                    <tr>
                        <td><samp>{process if (i == 0) else ''}</samp></td>
                        <td><samp>{tool}</samp></td>
                        <td><samp>{version}</samp></td>
                    </tr>
                    """
                )
            )
        html.append("</tbody>")
    html.append("</table>")
    return "\\n".join(html)


def _make_versions_unique_html(versions):
    unique_versions = []
    for process, tmp_versions in sorted(versions.items()):
        for i, (tool, version) in enumerate(sorted(tmp_versions.items())):
            tool_version = tool + "=" + version
            if tool_version not in unique_versions:
                unique_versions.append(tool_version)
    unique_versions.sort()
    html = [
        dedent(
            """\\
            <style>
            #nf-core-versions-unique tbody:nth-child(even) {
                background-color: #f2f2f2;
            }
            </style>
            <table class="table" style="width:100%" id="nf-core-versions-unique">
                <thead>
                    <tr>
                        <th> Software </th>
                        <th> Version  </th>
                    </tr>
                </thead>
            """
        )
    ]
    for tool_version in unique_versions:
        tool_version_split = tool_version.split("=")
        html.append("<tbody>")
        html.append(
            dedent(
                f"""\\
                <tr>
                    <td><samp>{tool_version_split[0]}</samp></td>
                    <td><samp>{tool_version_split[1]}</samp></td>
                </tr>
                """
            )
        )
        html.append("</tbody>")
    html.append("</table>")
    return "\\n".join(html)


versions_path, outdir, name, version, snakemake_version = sys.argv[1:6]
module_versions = {}
module_versions["NFCORE_CUTANDRUN:CUTANDRUN:CUSTOM_DUMPSOFTWAREVERSIONS"] = {
    "python": platform.python_version(),
    "yaml": yaml.__version__,
}
with open(versions_path) as f:
    workflow_versions = (yaml.load(f, Loader=yaml.BaseLoader) or {}) | module_versions
workflow_versions["Workflow"] = {
    "Snakemake": snakemake_version,
    name: version,
}
versions_mqc = {
    "parent_id": "software_versions",
    "parent_name": "Software Versions",
    "parent_description": "Details software versions used in the pipeline run",
    "id": "software-versions-by-process",
    "section_name": f"{name} software versions by process",
    "section_href": f"https://github.com/{name}",
    "plot_type": "html",
    "description": "are collected at run time from the software output.",
    "data": _make_versions_html(workflow_versions),
}
versions_mqc_unique = {
    "parent_id": "software_versions",
    "parent_name": "Software Versions",
    "parent_description": "Details software versions used in the pipeline run",
    "id": "software-versions-unique",
    "section_name": f"{name} Software Versions",
    "section_href": f"https://github.com/{name}",
    "plot_type": "html",
    "description": "are collected at run time from the software output.",
    "data": _make_versions_unique_html(workflow_versions),
}
with open(os.path.join(outdir, "software_versions.yml"), "w") as f:
    yaml.dump(workflow_versions, f, default_flow_style=False)
with open(os.path.join(outdir, "software_versions_mqc.yml"), "w") as f:
    yaml.dump(versions_mqc, f, default_flow_style=False)
with open(os.path.join(outdir, "software_versions_unique_mqc.yml"), "w") as f:
    yaml.dump(versions_mqc_unique, f, default_flow_style=False)
with open(os.path.join(outdir, "local_versions.yml"), "w") as f:
    yaml.dump(module_versions, f, default_flow_style=False)
