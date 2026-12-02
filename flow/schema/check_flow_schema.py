#!/usr/bin/env python3
"""Check the Flow schemas against the pipeline code they describe.

For flow/schema/rnaseq.json and flow/schema/prepare_genome.json:
  * every parameter is a parameter of the pipeline (nextflow_schema.json),
    with a compatible type, and every `valid` value is allowed by the pipeline;
  * every process named in `execution_output` or `outputs` exists: each
    `:`-separated part is a process or workflow name (or alias) used in the
    workflow the schema belongs to, and the last part is a process.

Run from the repository root:  python3 flow/schema/check_flow_schema.py
Exits with status 1 if anything does not match.
"""

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

# Flow schema -> the script Flow runs for it
SCHEMAS = {
    "flow/schema/rnaseq.json": "main.nf",
    "flow/schema/prepare_genome.json": "prepare_genome.nf",
}

# Which Flow schema an `execution_output` looks in: the RNA-Seq form is filled
# from genome-preparation runs.
EXECUTION_OUTPUT_SOURCE = {
    "flow/schema/rnaseq.json": "prepare_genome.nf",
}

# Flow parameter type -> pipeline parameter types it can be passed to
TYPE_COMPATIBLE = {
    "string": {"string"},
    "number": {"integer", "number"},
    "boolean": {"boolean"},
    "data": {"string"},
    "csv": {"string"},
    "hidden": {"string", "boolean", "integer", "number"},
}

INCLUDE_RE = re.compile(r"include\s*\{([^}]*)\}\s*from\s*['\"]([^'\"]+)['\"]")
PROCESS_RE = re.compile(r"^\s*process\s+(\w+)\s*\{", re.M)
WORKFLOW_RE = re.compile(r"^\s*workflow\s+(\w+)\s*\{", re.M)


def pipeline_params():
    schema = json.loads((ROOT / "nextflow_schema.json").read_text())
    groups = schema.get("$defs") or schema.get("definitions") or {}
    params = {}
    for group in groups.values():
        params.update(group.get("properties", {}))
    return params


def resolve(script, target):
    """Path of the script an include statement in `script` points at."""
    path = (script.parent / target).resolve()
    if path.is_dir():
        return path / "main.nf"
    if path.suffix != ".nf":
        path = path.with_name(path.name + ".nf")
    return path


def reachable_names(entry):
    """Names (as they appear in task names) of every process and workflow
    reachable from `entry`, mapped to True for processes, False for workflows."""
    names = {}
    seen = set()

    def visit(script):
        if script in seen or not script.exists():
            return
        seen.add(script)
        text = script.read_text()
        for match in INCLUDE_RE.finditer(text):
            target = match.group(2)
            if target.startswith("plugin/"):
                continue
            source = resolve(script, target)
            if not source.exists():
                continue
            source_text = source.read_text()
            processes = set(PROCESS_RE.findall(source_text))
            workflows = set(WORKFLOW_RE.findall(source_text))
            for item in match.group(1).split(";"):
                parts = item.split()
                if not parts:
                    continue
                original, alias = parts[0], parts[-1]
                if original in processes:
                    names[alias] = True
                elif original in workflows:
                    names[alias] = False
            visit(source)

    visit(ROOT / entry)
    return names


def check_process(name, names, where, errors):
    parts = name.split(":")
    for part in parts:
        if part not in names:
            errors.append(f"{where}: '{part}' is not a process or workflow reachable from the script")
            return
    if not names[parts[-1]]:
        errors.append(f"{where}: '{parts[-1]}' is a workflow, not a process")


def main():
    params = pipeline_params()
    errors = []

    for schema_path, entry in SCHEMAS.items():
        flow = json.loads((ROOT / schema_path).read_text())
        names = reachable_names(entry)
        source_entry = EXECUTION_OUTPUT_SOURCE.get(schema_path, entry)
        source_names = reachable_names(source_entry)

        for section in flow["inputs"]:
            for key, spec in section["params"].items():
                where = f"{schema_path}: {key}"
                param = spec.get("param", key)
                if param not in params:
                    errors.append(f"{where}: not a parameter of the pipeline")
                    continue
                upstream = params[param]
                upstream_types = upstream.get("type")
                if isinstance(upstream_types, str):
                    upstream_types = [upstream_types]
                allowed = TYPE_COMPATIBLE.get(spec.get("type"), set())
                if not allowed.intersection(upstream_types):
                    errors.append(f"{where}: Flow type '{spec.get('type')}' but pipeline type {upstream_types}")
                if "enum" in upstream:
                    for value in spec.get("valid", []):
                        if value not in upstream["enum"]:
                            errors.append(f"{where}: value '{value}' is not accepted by the pipeline {upstream['enum']}")
                process = (spec.get("execution_output") or {}).get("process")
                if process:
                    check_process(process, source_names, f"{where} (execution_output, in {source_entry})", errors)

        for output in flow["outputs"]:
            check_process(output["process"], names, f"{schema_path}: output '{output['name']}'", errors)

    if errors:
        print("\n".join(errors))
        return 1
    print("Flow schemas match the pipeline parameters and process names.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
