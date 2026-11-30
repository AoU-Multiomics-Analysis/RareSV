"""Check workflow-level expressions and render commands with localized paths."""

import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import WDL


ROOT = Path(__file__).resolve().parents[1]


def descendants(node):
    yield node
    for child in node.children:
        yield from descendants(child)


class LocalCommandStdLib(WDL.StdLib.Base):
    def _virtualize_filename(self, filename):
        return filename


class CloudCommandStdLib(WDL.StdLib.Base):
    def _virtualize_filename(self, filename):
        return f"gs://test/task-commands/{Path(filename).name}"


def render_command(task, inputs, paths, directory, stdlib_class=LocalCommandStdLib):
    values = WDL.values_from_json(inputs, task.available_inputs, task.required_inputs)
    localized = WDL.Value.rewrite_env_paths(values, lambda value: str(paths[value.value]))
    stdlib = stdlib_class("1.0", write_dir=str(directory))
    return task.command.eval(localized, stdlib).value


def render_and_capture(task, inputs, paths, directory, stdlib_class=LocalCommandStdLib):
    rendered = render_command(task, inputs, paths, directory, stdlib_class)
    capture = directory / "captured.json"
    fake_rscript = directory / "Rscript"
    fake_rscript.write_text(
        f"#!{sys.executable}\n"
        "import json, os, sys\n"
        "with open(os.environ['CAPTURE'], 'w') as handle:\n"
        "    json.dump(sys.argv[1:], handle)\n",
        encoding="utf-8",
    )
    fake_rscript.chmod(0o755)
    env = dict(os.environ, CAPTURE=str(capture), PATH=str(directory) + os.pathsep + os.environ["PATH"])
    subprocess.run(["bash", "-c", rendered], cwd=directory, env=env, check=True)
    return json.loads(capture.read_text(encoding="utf-8"))


def check_commands(document, directory, files):
    tasks = {task.name: task for task in document.tasks}
    runtime = dict(docker_image="test/image:1", task_memory="2 GB", disk_gb=10)
    mask_spec = "INS,DEL+DUP+INS"
    uris = {name: f"gs://test/{name}" for name in
            ("gtf", "lof", "cov", "chr1", "chr2", "parsed_manifest", "significant_genes", "gene_results")}
    uris.update({key: uri for key, uri in files.items() if key != "chromosome"})
    paths = {}
    for name, uri in uris.items():
        paths[uri] = directory / f"local {name}'s $quoted file"
        paths[uri].touch()

    scan = dict(
        runtime,
        **files,
        cds_gtf=uris["gtf"],
        lof_table=uris["lof"],
        significant_genes=None,
        covariates=uris["cov"],
        covariate_columns="age,PC1",
        lof_missing_as_noncarrier=False,
        missing_pgen_as_reference=True,
        sv_masks=mask_spec,
        window_padding_bp=250,
        max_alt_af=0.01,
        max_missing=0.05,
    )
    args = render_and_capture(tasks["test_chromosome"], scan, paths, directory)
    assert args[:2] == ["/opt/sv-skato/sv_pgen_workflow.R", "scan"]
    for flag, key in (("pgen", "pgen"), ("pvar", "pvar"), ("psam", "psam"),
                      ("phenotype-bed", "phenotype_bed"), ("gtf", "gtf"), ("lof", "lof"),
                      ("covariates", "cov")):
        assert args[args.index("--" + flag) + 1] == str(paths[uris[key]])
    assert "--unknown-unlisted-lof" in args
    assert "--missing-pgen-as-reference" in args
    assert args[args.index("--sv-masks") + 1] == mask_spec
    assert "--significant-genes" not in args
    assert args[args.index("--window-padding-bp") + 1] == "250"
    follow_up = dict(scan, significant_genes=uris["significant_genes"])
    args = render_and_capture(tasks["test_chromosome"], follow_up, paths, directory)
    assert args[args.index("--significant-genes") + 1] == str(paths[uris["significant_genes"]])
    assert args[args.index("--sv-masks") + 1] == mask_spec
    args = render_and_capture(tasks["test_chromosome"],
                              dict(scan, cds_gtf=None, covariates=None, covariate_columns="",
                                   lof_missing_as_noncarrier=True, missing_pgen_as_reference=False),
                              paths, directory)
    assert all(flag not in args for flag in ("--gtf", "--covariates", "--covariate-cols",
                                            "--unknown-unlisted-lof", "--missing-pgen-as-reference"))

    results = [uris["chr1"], uris["chr2"]]
    paths[results[0]] = directory / "mask's file $(touch unexpected-command).tsv"
    paths[results[0]].touch()
    args = render_and_capture(tasks["gather_results"],
                              dict(runtime, masks=results, manifest=uris["parsed_manifest"],
                                   sv_masks=mask_spec, fdr_method="BH"),
                              paths, directory, CloudCommandStdLib)
    assert args[:2] == ["/opt/sv-skato/sv_pgen_workflow.R", "gather"]
    assert args[-2:] == ["--fdr-method", "BH"]
    assert args[args.index("--manifest") + 1] == str(paths[uris["parsed_manifest"]])
    assert args[args.index("--sv-masks") + 1] == mask_spec
    mask_list = args[args.index("--mask-list") + 1]
    assert "://" not in mask_list
    contents = (directory / mask_list).read_text(encoding="utf-8")
    assert contents.splitlines() == [str(paths[uri]) for uri in results]
    assert not (directory / "unexpected-command").exists()
    gene_results = uris["gene_results"]
    paths[gene_results] = directory / "gene's results $(touch unexpected-command).tsv"
    paths[gene_results].touch()
    for files in (results, []):
        args = render_and_capture(tasks["gather_follow_up"], dict(runtime, files=files, gene_results=gene_results),
                                  paths, directory, CloudCommandStdLib)
        assert args[:2] == ["/opt/sv-skato/sv_pgen_workflow.R", "gather-follow-up"]
        assert args[args.index("--gene-results") + 1] == str(paths[gene_results])
        assert not (directory / "unexpected-command").exists()
        follow_up_list = args[args.index("--follow-up-list") + 1]
        assert "://" not in follow_up_list
        assert (directory / follow_up_list).read_text(encoding="utf-8").splitlines() == [
            str(paths[uri]) for uri in files
        ]


def check_follow_up_rows(document, directory):
    task = next(task for task in document.tasks if task.name == "gather_results")
    output = next(output for output in task.outputs if output.name == "follow_up_rows")

    class OutputStdLib(WDL.StdLib.Base):
        def _devirtualize_filename(self, filename):
            return str(directory / filename)

    stdlib = OutputStdLib("1.0")
    manifest = directory / "follow_up_manifest.tsv"
    manifest.touch()
    assert output.expr.eval(WDL.Env.Bindings(), stdlib).json == []
    row = ["chr21", "gs://test/21.pgen", "gs://test/21.pvar", "gs://test/21.psam", "gs://test/21.bed"]
    manifest.write_text("\t".join(row) + "\n", encoding="utf-8")
    assert output.expr.eval(WDL.Env.Bindings(), stdlib).json == [row]


def resolve_run_settings(document, directory, inputs, parsed=None):
    workflow = document.workflow
    env = WDL.values_from_json(inputs, workflow.available_inputs, workflow.required_inputs, namespace="sv_skato")
    stdlib = LocalCommandStdLib("1.0", write_dir=str(directory))
    for declaration in workflow.inputs:
        if not env.has_binding(declaration.name):
            value = declaration.expr.eval(env, stdlib) if declaration.expr else WDL.Value.Null()
            env = env.bind(declaration.name, value.coerce(declaration.type))
    env = env.bind("parse_run_manifest.settings", parsed if parsed is not None else WDL.Value.Null())
    for declaration in workflow.body:
        if isinstance(declaration, WDL.Tree.Decl):
            env = env.bind(declaration.name, declaration.expr.eval(env, stdlib).coerce(declaration.type))
    return env, stdlib


def check_run_manifest(document, directory):
    directory.mkdir()
    task = next(task for task in document.tasks if task.name == "parse_run_manifest")
    manifest = directory / "run's settings $(touch unexpected-command).tsv"
    uri = "gs://test/run.tsv"
    inputs = {"manifest": uri, "docker_image": "test/image:1"}
    command = render_command(task, inputs, {uri: manifest}, directory, CloudCommandStdLib)
    expected = {
        "chromosome_manifest": "gs://test/chromosomes' $quoted.tsv",
        "lof_table": "gs://test/lof.tsv.gz",
        "cds_gtf": "gs://test/genes.gtf.gz",
        "covariates": 'gs://test/covariates "quoted" \\file.tsv',
        "covariate_columns": "age,PC1",
        "lof_missing_as_noncarrier": False,
        "missing_pgen_as_reference": True,
        "sv_masks": "DEL,DUP,INS,DEL+DUP,DEL+INS,DUP+INS,DEL+DUP+INS",
        "window_padding_bp": 0,
        "max_alt_af": 0.02,
        "max_missing": 0.0,
        "fdr_method": "BH",
        "follow_up": False,
        "docker_image": "test/image:manifest",
        "scan_memory": "14 GB",
        "scan_disk_gb": 151,
        "gather_memory": "6 GB",
        "gather_disk_gb": 30,
    }
    rows = [f"{key}\t{str(value).lower() if isinstance(value, bool) else value}"
            for key, value in expected.items()]
    manifest.write_bytes(("\ufeffparameter\tvalue\r\n" + "\r\n".join(rows)).encode("utf-8"))
    subprocess.run(["bash", "-c", command], cwd=directory, check=True)
    assert not (directory / "unexpected-command").exists()
    settings_type = task.outputs[0].type
    settings_path = directory / "run_settings.json"
    parsed = WDL.Value.from_json(settings_type, json.loads(settings_path.read_text(encoding="utf-8")))
    env, stdlib = resolve_run_settings(document, directory, {"sv_skato.run_manifest": uri}, parsed)
    for name, value in expected.items():
        assert env[f"selected_{name}"].json == value, name

    parser_call = next(node for node in document.workflow.body
                       if isinstance(node, WDL.Tree.Call) and node.name == "parse_manifest")
    chromosome_input = parser_call.inputs["manifest"].eval(env, stdlib)
    assert isinstance(chromosome_input, WDL.Value.File)
    assert chromosome_input.value == expected["chromosome_manifest"]
    chromosome_manifest = directory / "local chromosomes' file.tsv"
    chromosome_manifest.write_text("chromosome\tpgen\tpvar\tpsam\tphenotype_bed\n"
                                   "21\tgs://test/pgen\tgs://test/pvar\tgs://test/psam\tgs://test/bed\n",
                                   encoding="utf-8")
    parser = next(t for t in document.tasks if t.name == "parse_manifest")
    rendered = render_command(parser, {key: expr.eval(env, stdlib).json for key, expr in parser_call.inputs.items()},
                              {chromosome_input.value: chromosome_manifest}, directory)
    subprocess.run(["bash", "-c", rendered], cwd=directory, check=True)
    fields = (directory / "manifest_rows.tsv").read_text(encoding="utf-8").strip().split("\t")
    assert fields == ["21", "gs://test/pgen", "gs://test/pvar", "gs://test/psam", "gs://test/bed"]

    scatter = next(node for node in document.workflow.body if isinstance(node, WDL.Tree.Scatter))
    scan_call = next(node for node in scatter.body if isinstance(node, WDL.Tree.Call))
    row = WDL.Value.Array(WDL.Type.String(), [WDL.Value.String(field) for field in fields])
    scan_env = env.bind(scatter.variable, row)
    for declaration in scatter.body:
        if isinstance(declaration, WDL.Tree.Decl):
            value = declaration.expr.eval(scan_env, stdlib)
            scan_env = scan_env.bind(declaration.name, value.coerce(declaration.type))
    for name in ("lof_table", "cds_gtf", "covariates"):
        value = scan_call.inputs[name].eval(scan_env, stdlib)
        assert isinstance(value, WDL.Value.File)
        assert value.value == expected[name]
    scan_inputs = {key: expr.eval(scan_env, stdlib).json for key, expr in scan_call.inputs.items()}
    scan_inputs["significant_genes"] = None
    paths = {scan_inputs[key]: directory / f"local {key}'s file"
             for key in ("pgen", "pvar", "psam", "phenotype_bed", "lof_table", "cds_gtf", "covariates")}
    for path in paths.values():
        path.touch()
    scan = next(t for t in document.tasks if t.name == "test_chromosome")
    args = render_and_capture(scan, scan_inputs, paths, directory, CloudCommandStdLib)
    for flag, key in (("--lof", "lof_table"), ("--gtf", "cds_gtf"), ("--covariates", "covariates")):
        assert args[args.index(flag) + 1] == str(paths[expected[key]])
    assert args[args.index("--sv-masks") + 1] == expected["sv_masks"]
    assert "--missing-pgen-as-reference" in args
    assert "--unknown-unlisted-lof" in args

    env, _ = resolve_run_settings(document, directory, {"sv_skato.run_manifest": uri, "sv_skato.follow_up": True},
                                  parsed)
    assert not env["selected_follow_up"].value

    manifest.write_text("parameter\tvalue\n" + "\n".join(rows[:2]), encoding="utf-8")
    subprocess.run(["bash", "-c", command], cwd=directory, check=True)
    parsed = WDL.Value.from_json(settings_type, json.loads(settings_path.read_text(encoding="utf-8")))
    env, _ = resolve_run_settings(document, directory, {"sv_skato.run_manifest": uri}, parsed)
    assert env["selected_docker_image"].value == "epadhi/raresv:main"
    assert not env["selected_missing_pgen_as_reference"].value
    assert isinstance(env["selected_cds_gtf"], WDL.Value.Null)

    direct = {"sv_skato.chromosome_manifest": uri, "sv_skato.lof_table": "gs://test/direct-lof",
              "sv_skato.missing_pgen_as_reference": True}
    env, _ = resolve_run_settings(document, directory, direct)
    assert env["selected_chromosome_manifest"].value == uri
    assert env["selected_lof_table"].value == direct["sv_skato.lof_table"]
    assert env["selected_missing_pgen_as_reference"].value

    for lines, error in [
        ([], "expected header"),
        ([rows[0]], "missing required parameter lof_table"),
        (rows[:2] + [rows[0]], "duplicate parameter chromosome_manifest"),
        (rows[:2] + ["sv_maks\tINS"], "unknown parameter sv_maks"),
        (rows[:2] + ["max_missing\t1.3"], "max_missing"),
        (rows[:2] + ["window_padding_bp\t2.5"], "window_padding_bp"),
        (rows[:2] + ["follow_up\tyes"], "follow_up"),
        (rows[:2] + ["covariates\tgs://test/covariates"], "covariates and covariate_columns"),
        ([rows[0], "lof_table\t/local/lof.tsv"], "expected a gs:// path for lof_table"),
    ]:
        manifest.write_text("parameter\tvalue\n" + "\n".join(lines) if lines else "", encoding="utf-8")
        result = subprocess.run(["bash", "-c", command], cwd=directory, capture_output=True, text=True)
        assert result.returncode and error in result.stderr, result.stderr
    unresolved = render_command(task, inputs, {uri: uri}, directory)
    result = subprocess.run(["bash", "-c", unresolved], cwd=directory, capture_output=True, text=True)
    assert result.returncode and "Localization error for run manifest" in result.stderr


def check_manifest(document, directory):
    manifest = directory / "chr21 manifest's $quoted path.tsv"
    uri = "gs://test/chr21_manifest.tsv"
    output = directory / "inputs.json"
    command = [
        sys.executable, str(ROOT / "scripts/prepare_sv_skato_inputs.py"),
        "--manifest", uri,
        "--lof-table", "gs://test/lof.tsv", "--output", str(output),
    ]
    subprocess.run(command, check=True)
    inputs = json.loads(output.read_text(encoding="utf-8"))
    assert "sv_skato.cds_gtf" not in inputs
    assert "sv_skato.window_padding_bp" not in inputs
    assert "sv_skato.docker_image" not in inputs
    assert "sv_skato.missing_pgen_as_reference" not in inputs
    assert "sv_skato.follow_up" not in inputs
    assert "sv_skato.sv_masks" not in inputs
    values = WDL.values_from_json(inputs,
                                  document.workflow.available_inputs, document.workflow.required_inputs,
                                  namespace="sv_skato")
    assert isinstance(values["chromosome_manifest"], WDL.Value.File)
    assert values["chromosome_manifest"].value == uri
    image_input = next(item for item in document.workflow.inputs if item.name == "docker_image")
    default_image = image_input.expr.eval(values, LocalCommandStdLib("1.0", write_dir=str(directory)))
    assert default_image.value == "epadhi/raresv:main"
    subprocess.run(command + ["--cds-gtf", "gs://test/cds.gtf", "--window-padding-bp", "0",
                              "--docker-image", "test/image:2", "--missing-pgen-as-reference",
                              "--no-follow-up", "--sv-masks", "INS,DEL+DUP+INS"], check=True)
    values = WDL.values_from_json(json.loads(output.read_text(encoding="utf-8")),
                                  document.workflow.available_inputs, document.workflow.required_inputs,
                                  namespace="sv_skato")
    assert isinstance(values["cds_gtf"], WDL.Value.File)
    assert values["cds_gtf"].value == "gs://test/cds.gtf"
    assert values["window_padding_bp"].value == 0
    assert values["docker_image"].value == "test/image:2"
    assert values["missing_pgen_as_reference"].value is True
    assert values["follow_up"].value is False
    assert values["sv_masks"].value == "INS,DEL+DUP+INS"
    task = next(task for task in document.tasks if task.name == "parse_manifest")
    inputs = {"manifest": uri, "docker_image": "test/image:1"}
    rendered = render_command(task, inputs, {uri: manifest}, directory)
    header = "phenotype_bed\tpsam\tchromosome\tpgen\tpvar\n"
    row = "gs://test/rna's $file.bed.gz\tgs://test/chr21.psam\tchr21\tgs://test/chr21.pgen\tgs://test/chr21.pvar\n"
    manifest.write_text("\ufeff" + (header + row).replace("\n", "\r\n"), encoding="utf-8")
    subprocess.run(["bash", "-c", rendered], cwd=directory, check=True)
    fields = (directory / "manifest_rows.tsv").read_text(encoding="utf-8").rstrip("\n").split("\t")
    assert fields == ["chr21", "gs://test/chr21.pgen", "gs://test/chr21.pvar",
                      "gs://test/chr21.psam", "gs://test/rna's $file.bed.gz"]
    scatter = next(node for node in document.workflow.body if isinstance(node, WDL.Tree.Scatter))
    row_value = WDL.Value.Array(WDL.Type.String(), [WDL.Value.String(field) for field in fields])
    env = WDL.Env.Bindings().bind(scatter.variable, row_value)
    stdlib = LocalCommandStdLib("1.0", write_dir=str(directory))
    for declaration in scatter.body:
        if isinstance(declaration, WDL.Tree.Decl):
            env = env.bind(declaration.name, declaration.expr.eval(env, stdlib).coerce(declaration.type))
    scan_task = next(task for task in document.tasks if task.name == "test_chromosome")
    scan_call = next(node for node in scatter.body if isinstance(node, WDL.Tree.Call)
                     and node.name == "test_chromosome")
    scan_inputs = {"chromosome": scan_call.inputs["chromosome"].eval(env, stdlib).json}
    for key, uri_value in zip(("pgen", "pvar", "psam", "phenotype_bed"), fields[1:]):
        assert isinstance(scan_task.required_inputs[key].type, WDL.Type.File)
        value = scan_call.inputs[key].eval(env, stdlib)
        assert isinstance(value, WDL.Value.File)
        assert value.value == uri_value
        scan_inputs[key] = value.json

    manifest.write_text(header + row + row.replace("\tchr21\t", "\t21\t"), encoding="utf-8")
    duplicate = subprocess.run(["bash", "-c", rendered], cwd=directory, capture_output=True, text=True)
    assert duplicate.returncode and "repeated chromosome" in duplicate.stderr
    manifest.write_text(header + row.replace("gs://test/chr21.psam", "/home/rstudio/chr21.psam"), encoding="utf-8")
    local_uri = subprocess.run(["bash", "-c", rendered], cwd=directory, capture_output=True, text=True)
    assert local_uri.returncode and "expected a gs:// path for psam" in local_uri.stderr
    manifest.write_text(header, encoding="utf-8")
    empty = subprocess.run(["bash", "-c", rendered], cwd=directory, capture_output=True, text=True)
    assert empty.returncode and "expected at least one chromosome row" in empty.stderr
    unresolved = render_command(task, inputs, {uri: uri}, directory)
    result = subprocess.run(["bash", "-c", unresolved], cwd=directory, capture_output=True, text=True)
    assert result.returncode and "Localization error for chromosome manifest" in result.stderr
    return scan_inputs


def main():
    document = WDL.load(str(ROOT / "wdl/sv_skato.wdl"))
    assert document.wdl_version == "1.0"
    assert not any(isinstance(node, WDL.Expr.Apply) and node.function_name.startswith("write_")
                   for node in descendants(document.workflow))
    with TemporaryDirectory() as temp:
        files = check_manifest(document, Path(temp))
        check_commands(document, Path(temp), files)
        check_follow_up_rows(document, Path(temp))
        check_run_manifest(document, Path(temp) / "run-manifest")
    print("PASS: workflow-scope file creation, TSV validation, and cloud-to-task file localization.")


if __name__ == "__main__":
    main()
