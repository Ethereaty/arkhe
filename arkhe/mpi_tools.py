"""Discover, validate, and configure a user-level MPI MrBayes for ARKHE."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence


OFFICIAL_MRBAYES_VERSION = "3.2.7a"
OFFICIAL_MRBAYES_SOURCE = (
    "https://github.com/NBISweden/MrBayes/archive/refs/tags/v3.2.7a.tar.gz"
)
CONFIG_NAME = "mrbayes_tool_config.json"
INSTALL_MANIFEST_NAME = "mrbayes_mpi_install_manifest.json"
VALIDATION_NAME = "mrbayes_mpi_validation.json"
VALIDATION_LOG_NAME = "mrbayes_mpi_validation.log"


class MpiToolError(RuntimeError):
    pass


def now_iso() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def default_tool_root() -> Path:
    configured = os.environ.get("ARKHE_TOOL_HOME", "").strip()
    return Path(configured).expanduser().resolve() if configured else (
        Path.home() / ".local" / "share" / "arkhe" / "tools"
    ).resolve()


def writable_tool_root(value: str | Path | None = None) -> Path:
    """Resolve a user tool root and reject package/system write targets."""
    from .configuration import ConfigurationError, validate_user_write_root

    root = Path(value).expanduser().resolve() if value else default_tool_root()
    try:
        return validate_user_write_root(root, purpose="ARKHE tool directory")
    except ConfigurationError as error:
        raise MpiToolError(str(error)) from error


def _resolve_command(value: str | Path | None) -> Path | None:
    if value is None or not str(value).strip():
        return None
    text = str(value).strip()
    found = shutil.which(text)
    candidate = Path(found or text).expanduser()
    return candidate.parent.resolve() / candidate.name if candidate.is_file() else None


def _run(command: Sequence[str], *, cwd: Path | None = None, timeout: int = 30) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        list(command),
        cwd=str(cwd) if cwd else None,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        timeout=timeout,
        check=False,
    )


def _architecture(path: Path) -> str:
    try:
        result = _run(("file", str(path)))
    except (OSError, subprocess.SubprocessError):
        return "unknown"
    return " ".join((result.stdout or result.stderr).strip().split()) or "unknown"


def _mpi_family_and_version(text: str) -> tuple[str, str]:
    normalized = " ".join(text.split())
    openmpi = re.search(r"(?:Open\s+MPI|OpenRTE)[^0-9]*([0-9]+(?:\.[0-9A-Za-z.-]+)+)", normalized, re.I)
    if openmpi:
        return "OpenMPI", openmpi.group(1)
    intel = re.search(r"Intel(?:\(R\))?\s+MPI[^0-9]*([0-9]+(?:\.[0-9A-Za-z.-]+)+)", normalized, re.I)
    if intel:
        return "IntelMPI", intel.group(1)
    mpich = re.search(r"(?:MPICH|HYDRA)[^0-9]*([0-9]+(?:\.[0-9A-Za-z.-]+)+)", normalized, re.I)
    if mpich:
        return "MPICH", mpich.group(1)
    return "unknown", "unknown"


@dataclass(frozen=True)
class MpiComponent:
    kind: str
    path: str
    family: str
    version: str
    installation_root: str
    architecture: str
    compiler: str = ""
    raw_version: str = ""

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class MpiEnvironment:
    compiler: MpiComponent | None
    launcher: MpiComponent | None
    compatible: bool
    reason: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "compiler": self.compiler.to_dict() if self.compiler else None,
            "launcher": self.launcher.to_dict() if self.launcher else None,
            "compatible": self.compatible,
            "reason": self.reason,
        }


@dataclass(frozen=True)
class MrBayesBuild:
    path: str
    version: str
    build_type: str
    startup_reports_mpi: bool
    architecture: str
    sha256: str
    startup_output: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def inspect_mpi_component(kind: str, value: str | Path | None) -> MpiComponent | None:
    path = _resolve_command(value)
    if path is None:
        return None
    probes = [(str(path), "--version"), (str(path), "-version"), (str(path), "-v")]
    if kind == "mpicc":
        probes.insert(0, (str(path), "--showme:version"))
    combined = ""
    family, version = "unknown", "unknown"
    for command in probes:
        try:
            result = _run(command)
        except (OSError, subprocess.SubprocessError):
            continue
        output = "\n".join(part for part in (result.stdout, result.stderr) if part).strip()
        if not output:
            continue
        if not combined:
            combined = output
        probed_family, probed_version = _mpi_family_and_version(output)
        if probed_family != "unknown":
            combined = output
            family, version = probed_family, probed_version
            break
    compiler = ""
    if kind == "mpicc":
        for arguments in (("--showme:command",), ("-show",)):
            try:
                result = _run((str(path), *arguments))
            except (OSError, subprocess.SubprocessError):
                continue
            compiler = " ".join((result.stdout or result.stderr).strip().split())
            if compiler:
                break
    return MpiComponent(
        kind=kind,
        path=str(path),
        family=family,
        version=version,
        installation_root=str(path.parent.parent),
        architecture=_architecture(path),
        compiler=compiler,
        raw_version=combined,
    )


def validate_mpi_pair(
    compiler: MpiComponent | None,
    launcher: MpiComponent | None,
) -> tuple[bool, str]:
    if compiler is None:
        return False, "mpicc was not found"
    if launcher is None:
        return False, "mpirun/mpiexec was not found"
    if "unknown" in {compiler.family, launcher.family}:
        return False, "MPI family could not be verified for both components"
    if compiler.family != launcher.family:
        return False, f"MPI family mismatch: {compiler.family} compiler vs {launcher.family} launcher"
    if compiler.version != launcher.version:
        return False, f"MPI version mismatch: {compiler.version} compiler vs {launcher.version} launcher"
    if compiler.installation_root != launcher.installation_root:
        return False, "MPI compiler and launcher do not share the same installation root"
    compiler_arch = compiler.architecture.lower()
    launcher_arch = launcher.architecture.lower()
    known = ("arm64", "x86_64", "aarch64")
    compiler_tokens = {item for item in known if item in compiler_arch}
    launcher_tokens = {item for item in known if item in launcher_arch}
    if compiler_tokens and launcher_tokens and compiler_tokens.isdisjoint(launcher_tokens):
        return False, "MPI compiler and launcher architectures differ"
    return True, "MPI compiler and launcher are a verified matching pair"


def discover_mpi_environment(
    *,
    mpicc: str | Path | None = None,
    launcher: str | Path | None = None,
) -> MpiEnvironment:
    compiler_value = mpicc or os.environ.get("ARKHE_MPICC") or shutil.which("mpicc")
    launcher_value = (
        launcher
        or os.environ.get("ARKHE_MPIRUN")
        or shutil.which("mpirun")
        or shutil.which("mpiexec")
    )
    compiler = inspect_mpi_component("mpicc", compiler_value)
    runtime = inspect_mpi_component("launcher", launcher_value)
    compatible, reason = validate_mpi_pair(compiler, runtime)
    return MpiEnvironment(compiler, runtime, compatible, reason)


def inspect_mrbayes(value: str | Path | None) -> MrBayesBuild | None:
    path = _resolve_command(value)
    if path is None:
        return None
    outputs: list[str] = []
    for arguments in (("-v",), ("--version",)):
        try:
            result = _run((str(path), *arguments))
        except (OSError, subprocess.SubprocessError):
            continue
        output = "\n".join(part for part in (result.stdout, result.stderr) if part).strip()
        if output:
            outputs.append(output)
            if re.search(r"MrBayes|Features", output, re.I):
                break
    startup = "\n".join(outputs)
    version_match = re.search(r"MrBayes\s+(?:v(?:ersion)?\s*)?([0-9][0-9A-Za-z._-]*)", startup, re.I)
    if version_match is None:
        version_match = re.search(r"(?im)^\s*Version\s*:\s*([0-9][0-9A-Za-z._-]*)", startup)
    version = version_match.group(1) if version_match else "unknown"
    mpi_evidence = bool(
        re.search(r"(?im)^\s*Features\s*:.*\bMPI\b", startup)
        or re.search(r"(?i)MPI[- ]enabled|parallel version.*MPI|MPI version", startup)
    )
    return MrBayesBuild(
        path=str(path),
        version=version,
        build_type="MPI" if mpi_evidence else "SERIAL_MRBAYES",
        startup_reports_mpi=mpi_evidence,
        architecture=_architecture(path),
        sha256=sha256_file(path),
        startup_output=startup,
    )


def default_mpi_processes(nruns: int, nchains: int, override: int | None = None) -> int:
    if nruns < 1 or nchains < 1:
        raise ValueError("nruns and nchains must be positive")
    total = nruns * nchains
    if override is None:
        return total
    if override < 1:
        raise ValueError("MPI process override must be positive")
    return min(total, override)


def combined_resource_ceiling(iqtree_max_threads: int | None, mpi_processes: int) -> int | None:
    if mpi_processes < 1:
        raise ValueError("MPI processes must be positive")
    return None if iqtree_max_threads is None else iqtree_max_threads + mpi_processes


def resolve_mrbayes_execution(
    mrbayes: str | Path | None,
    *,
    result_label: str,
    nruns: int,
    nchains: int,
    allow_serial: bool = False,
    mpi_override: int | None = None,
    tool_root: str | Path | None = None,
) -> dict[str, Any]:
    """Resolve execution without changing any scientific MCMC parameter."""
    status = discover_mrbayes_status(tool_root)
    selected = status.get("mrbayes")
    if status.get("mrbayes_status") == "MPI_MRBAYES_VERIFIED" and isinstance(selected, Mapping):
        mpi = status.get("mpi_environment", {})
        launcher = mpi.get("launcher") if isinstance(mpi, Mapping) else None
        processes = default_mpi_processes(nruns, nchains, mpi_override)
        return {
            "status": "MPI_MRBAYES_VERIFIED",
            "build": "MPI",
            "mrbayes_path": str(selected.get("path")),
            "mrbayes_version": str(selected.get("version")),
            "mrbayes_sha256": str(selected.get("sha256")),
            "mpi_verified": True,
            "mpi_family": launcher.get("family") if isinstance(launcher, Mapping) else "unknown",
            "mpi_version": launcher.get("version") if isinstance(launcher, Mapping) else "unknown",
            "mpicc": (mpi.get("compiler") or {}).get("path") if isinstance(mpi, Mapping) else "",
            "launcher": launcher.get("path") if isinstance(launcher, Mapping) else "",
            "nruns": nruns,
            "nchains": nchains,
            "total_chains": nruns * nchains,
            "effective_processes": processes,
            "command_prefix": [launcher.get("path"), "-np", str(processes), selected.get("path")]
            if isinstance(launcher, Mapping) else [],
            "serial_fallback_confirmed": False,
        }
    build = inspect_mrbayes(mrbayes)
    if build is None:
        raise MpiToolError("MrBayes executable was not found")
    if build.build_type == "MPI":
        raise MpiToolError("MPI MrBayes was found but has not passed ARKHE's live MPI smoke test")
    is_test = result_label == "TEST"
    if not is_test and not allow_serial:
        raise MpiToolError(
            "MPI MrBayes is not verified; exploratory/formal serial fallback requires explicit confirmation"
        )
    return {
        "status": "SERIAL_MRBAYES",
        "build": "serial",
        "mrbayes_path": build.path,
        "mrbayes_version": build.version,
        "mrbayes_sha256": build.sha256,
        "mpi_verified": False,
        "mpi_family": "unavailable",
        "mpi_version": "unavailable",
        "mpicc": "",
        "launcher": "",
        "nruns": nruns,
        "nchains": nchains,
        "total_chains": nruns * nchains,
        "effective_processes": 1,
        "command_prefix": [build.path],
        "serial_fallback_confirmed": bool(allow_serial),
        "reason": "MPI unavailable or declined",
    }


def _smoke_nexus() -> str:
    return """#NEXUS
begin data;
dimensions ntax=4 nchar=12;
format datatype=dna missing=? gap=-;
matrix
A ACGTACGTACGT
B ACGTACGTACGA
C ACGTTCGTACGA
D TCGTTCGTACGA
;
end;
begin mrbayes;
set autoclose=yes nowarn=yes;
lset nst=1 rates=equal;
mcmcp ngen=100 samplefreq=10 printfreq=10 diagnfreq=50 nruns=2 nchains=4 savebrlens=yes filename=arkhe_mpi_smoke;
mcmc;
sumt burninfrac=0.25;
sump burninfrac=0.25;
end;
"""


def _contains_mpi_error(text: str) -> bool:
    patterns = (
        r"MPI_ABORT",
        r"not enough slots",
        r"failed to start.*process",
        r"orted.*error",
        r"HYDRA.*error",
        r"segmentation fault",
    )
    return any(re.search(pattern, text, re.I) for pattern in patterns)


def run_mpi_smoke_test(
    mrbayes: str | Path,
    mpi: MpiEnvironment,
    output_dir: str | Path,
    *,
    processes: int = 8,
    timeout: int = 180,
) -> dict[str, Any]:
    if not mpi.compatible or mpi.launcher is None or mpi.compiler is None:
        raise MpiToolError(mpi.reason)
    build = inspect_mrbayes(mrbayes)
    if build is None:
        raise MpiToolError("MrBayes executable was not found")
    if not build.startup_reports_mpi:
        raise MpiToolError("MrBayes startup/build information does not report MPI support")
    build_arch = build.architecture.lower()
    launcher_arch = mpi.launcher.architecture.lower()
    for architecture in ("arm64", "x86_64", "aarch64"):
        if architecture in build_arch and architecture not in launcher_arch:
            raise MpiToolError("MrBayes and the MPI launcher architectures differ")
    from .configuration import ConfigurationError, validate_user_write_root

    try:
        root = validate_user_write_root(output_dir, purpose="MPI validation output directory")
    except ConfigurationError as error:
        raise MpiToolError(str(error)) from error
    root.mkdir(parents=True, exist_ok=True)
    nexus = root / "arkhe_mpi_smoke.nex"
    nexus.write_text(_smoke_nexus(), encoding="utf-8")
    command = [mpi.launcher.path, "-np", str(processes), build.path, nexus.name]
    started = now_iso()
    try:
        result = _run(command, cwd=root, timeout=timeout)
        timed_out = False
    except subprocess.TimeoutExpired as error:
        result = subprocess.CompletedProcess(command, 124, error.stdout or "", error.stderr or "timeout")
        timed_out = True
    ended = now_iso()
    combined = "\n".join((build.startup_output, result.stdout or "", result.stderr or ""))
    output_files = sorted(
        path for path in root.glob("arkhe_mpi_smoke*")
        if path != nexus and path.is_file() and path.stat().st_size > 0
    )
    parameter_files = [path for path in output_files if path.suffix == ".p"]
    tree_files = [path for path in output_files if path.suffix == ".t"]
    consensus_files = [path for path in output_files if path.name.endswith(".con.tre")]
    completion = bool(re.search(r"(?:Analysis completed|MCMC completed|MrBayes > quit|successfully)", combined, re.I))
    passed = all(
        (
            result.returncode == 0,
            not timed_out,
            build.startup_reports_mpi,
            len(parameter_files) >= 2,
            len(tree_files) >= 2,
            bool(consensus_files),
            not _contains_mpi_error(combined),
            completion,
        )
    )
    report: dict[str, Any] = {
        "schema_version": 1,
        "status": "MPI_MRBAYES_VERIFIED" if passed else "MPI_MRBAYES_VALIDATION_FAILED",
        "verified": passed,
        "started_at": started,
        "ended_at": ended,
        "mrbayes": build.to_dict(),
        "mpi": mpi.to_dict(),
        "command": command,
        "processes": processes,
        "scientific_parameters": {"nruns": 2, "nchains": 4, "total_chains": 8},
        "test_input": {"path": str(nexus), "sha256": sha256_file(nexus)},
        "return_code": result.returncode,
        "timed_out": timed_out,
        "stdout": result.stdout or "",
        "stderr": result.stderr or "",
        "outputs": {str(path): sha256_file(path) for path in output_files},
        "checks": {
            "startup_reports_mpi": build.startup_reports_mpi,
            "multiple_processes_requested": processes == 8,
            "two_parameter_files": len(parameter_files) >= 2,
            "two_tree_files": len(tree_files) >= 2,
            "consensus_tree": bool(consensus_files),
            "completion_marker": completion,
            "no_mpi_error": not _contains_mpi_error(combined),
        },
    }
    (root / VALIDATION_NAME).write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (root / VALIDATION_LOG_NAME).write_text(
        "COMMAND: " + " ".join(command) + "\n\nSTDOUT\n" + (result.stdout or "")
        + "\nSTDERR\n" + (result.stderr or ""),
        encoding="utf-8",
    )
    return report


def _read_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    return value if isinstance(value, dict) else {}


def validation_is_current(report: Mapping[str, Any]) -> tuple[bool, str]:
    if not report.get("verified") or report.get("status") != "MPI_MRBAYES_VERIFIED":
        return False, "saved MPI smoke test did not pass"
    build = report.get("mrbayes")
    mpi = report.get("mpi")
    if not isinstance(build, Mapping) or not isinstance(mpi, Mapping):
        return False, "validation report is incomplete"
    path = Path(str(build.get("path", "")))
    if not path.is_file():
        return False, "validated MrBayes executable is missing"
    if sha256_file(path) != str(build.get("sha256", "")):
        return False, "validated MrBayes executable hash changed"
    if str(build.get("build_type")) != "MPI" or not build.get("startup_reports_mpi"):
        return False, "validated executable is not recorded as an MPI build"
    runtime = mpi.get("launcher")
    compiler = mpi.get("compiler")
    for component, name in ((runtime, "launcher"), (compiler, "compiler")):
        if not isinstance(component, Mapping) or not Path(str(component.get("path", ""))).is_file():
            return False, f"validated MPI {name} is missing"
    return True, "saved validation paths and executable hash are current"


def configure_existing_mrbayes(
    mrbayes: str | Path,
    *,
    mpicc: str | Path,
    launcher: str | Path,
    tool_root: str | Path | None = None,
) -> dict[str, Any]:
    root = writable_tool_root(tool_root)
    validation_dir = root / "manifests" / "mrbayes_mpi_validation"
    mpi = discover_mpi_environment(mpicc=mpicc, launcher=launcher)
    report = run_mpi_smoke_test(mrbayes, mpi, validation_dir)
    if not report["verified"]:
        raise MpiToolError(f"MPI smoke test failed; see {validation_dir / VALIDATION_NAME}")
    config = {
        "schema_version": 1,
        "configured_at": now_iso(),
        "mrbayes": str(Path(mrbayes).expanduser().resolve()),
        "mpicc": mpi.compiler.path if mpi.compiler else "",
        "launcher": mpi.launcher.path if mpi.launcher else "",
        "validation_report": str(validation_dir / VALIDATION_NAME),
    }
    config_path = root / "manifests" / CONFIG_NAME
    config_path.parent.mkdir(parents=True, exist_ok=True)
    config_path.write_text(json.dumps(config, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return config


def write_install_manifest(
    tool_root: str | Path,
    manifest: Mapping[str, Any],
) -> Path:
    """Write the stable user-level installation record, including failed validation."""
    root = writable_tool_root(tool_root)
    path = root / "manifests" / INSTALL_MANIFEST_NAME
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(dict(manifest), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return path


def _mrbayes_configure_command(prefix: Path) -> list[str]:
    return ["./configure", "--with-mpi", "--without-beagle", f"--prefix={prefix}"]


def discover_mrbayes_status(tool_root: str | Path | None = None) -> dict[str, Any]:
    root = Path(tool_root).expanduser().resolve() if tool_root else default_tool_root()
    config_path = root / "manifests" / CONFIG_NAME
    config = _read_json(config_path)
    candidates: list[tuple[str, str | Path | None, Path | None]] = []
    if config:
        report_path = Path(str(config.get("validation_report", ""))).expanduser()
        candidates.append(("user_verified", config.get("mrbayes"), report_path))
    explicit = os.environ.get("ARKHE_MRBAYES")
    if explicit:
        candidates.append(("explicit", explicit, None))
    candidates.append(("system", shutil.which("mb") or shutil.which("mrbayes"), None))
    selected: MrBayesBuild | None = None
    source = "missing"
    verified = False
    verification_reason = "not tested"
    configured_mpi: MpiEnvironment | None = None
    for candidate_source, candidate, report_path in candidates:
        build = inspect_mrbayes(candidate)
        if build is None:
            continue
        if candidate_source == "user_verified" and report_path is not None:
            report = _read_json(report_path)
            verified, verification_reason = validation_is_current(report)
            if verified:
                mpi_record = report.get("mpi", {})
                if isinstance(mpi_record, Mapping):
                    configured_mpi = discover_mpi_environment(
                        mpicc=str(config.get("mpicc", "")), launcher=str(config.get("launcher", ""))
                    )
                selected, source = build, candidate_source
                break
        if selected is None or (build.startup_reports_mpi and selected.build_type != "MPI"):
            selected, source = build, candidate_source
    mpi = configured_mpi or discover_mpi_environment()
    return {
        "schema_version": 1,
        "checked_at": now_iso(),
        "tool_root": str(root),
        "selection_priority": ["user_verified", "explicit", "system", "serial", "missing"],
        "source": source,
        "mrbayes": selected.to_dict() if selected else None,
        "mrbayes_status": (
            "MPI_MRBAYES_VERIFIED" if selected and selected.build_type == "MPI" and verified
            else selected.build_type if selected else "MISSING"
        ),
        "mpi_environment": mpi.to_dict(),
        "mpi_verification": "passed" if verified else verification_reason,
        "config_path": str(config_path),
    }


def install_mrbayes_mpi(
    *,
    mpicc: str | Path,
    launcher: str | Path,
    tool_root: str | Path | None = None,
    source_url: str = OFFICIAL_MRBAYES_SOURCE,
    confirmed: bool = False,
) -> dict[str, Any]:
    if not confirmed:
        raise MpiToolError("User confirmation is required before downloading or compiling MrBayes")
    mpi = discover_mpi_environment(mpicc=mpicc, launcher=launcher)
    if not mpi.compatible or mpi.compiler is None or mpi.launcher is None:
        raise MpiToolError(mpi.reason)
    root = writable_tool_root(tool_root)
    prefix = root / "mrbayes" / f"{OFFICIAL_MRBAYES_VERSION}-mpi"
    logs = root / "manifests" / f"mrbayes-{OFFICIAL_MRBAYES_VERSION}-build"
    logs.mkdir(parents=True, exist_ok=True)
    archive = logs / "mrbayes-source.tar.gz"
    urllib.request.urlretrieve(source_url, archive)
    archive_hash = sha256_file(archive)
    with tempfile.TemporaryDirectory(prefix="arkhe-mrbayes-") as temporary:
        source_parent = Path(temporary)
        with tarfile.open(archive, "r:gz") as handle:
            handle.extractall(source_parent)
        sources = [path for path in source_parent.iterdir() if path.is_dir()]
        if len(sources) != 1:
            raise MpiToolError("Official source archive layout was not recognized")
        source = sources[0]
        configure = _mrbayes_configure_command(prefix)
        environment = dict(os.environ)
        environment["MPICC"] = mpi.compiler.path
        records: list[dict[str, Any]] = []
        for name, command in (("configure", configure), ("build", ["make"]), ("install", ["make", "install"])):
            result = subprocess.run(
                command,
                cwd=str(source),
                env=environment,
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                check=False,
            )
            (logs / f"{name}.stdout.log").write_text(result.stdout or "", encoding="utf-8")
            (logs / f"{name}.stderr.log").write_text(result.stderr or "", encoding="utf-8")
            records.append({"step": name, "command": command, "return_code": result.returncode})
            if result.returncode != 0:
                raise MpiToolError(f"MrBayes {name} failed; see {logs}")
    executable = prefix / "bin" / "mb"
    if not executable.is_file():
        raise MpiToolError("Installed MrBayes executable was not created")
    validation_dir = root / "manifests" / "mrbayes_mpi_validation"
    validation = run_mpi_smoke_test(executable, mpi, validation_dir)
    manifest = {
        "schema_version": 1,
        "created_at": now_iso(),
        "source_url": source_url,
        "source_version": OFFICIAL_MRBAYES_VERSION,
        "archive_path": str(archive),
        "archive_sha256": archive_hash,
        "prefix": str(prefix),
        "configure_command": configure,
        "mpi": mpi.to_dict(),
        "steps": records,
        "executable": str(executable),
        "executable_sha256": sha256_file(executable),
        "validation_report": str(validation_dir / VALIDATION_NAME),
        "verified": bool(validation.get("verified")),
    }
    manifest_path = write_install_manifest(root, manifest)
    if not validation.get("verified"):
        raise MpiToolError(f"Installation completed but MPI validation failed; see {manifest_path}")
    config = {
        "schema_version": 1,
        "configured_at": now_iso(),
        "mrbayes": str(executable),
        "mpicc": mpi.compiler.path,
        "launcher": mpi.launcher.path,
        "validation_report": str(validation_dir / VALIDATION_NAME),
    }
    (root / "manifests" / CONFIG_NAME).write_text(
        json.dumps(config, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def format_status(status: Mapping[str, Any]) -> str:
    mpi = status.get("mpi_environment", {})
    compiler = mpi.get("compiler") if isinstance(mpi, Mapping) else None
    launcher = mpi.get("launcher") if isinstance(mpi, Mapping) else None
    build = status.get("mrbayes")
    lines = [
        "ARKHE tool status",
        f"Tool directory: {status.get('tool_root')}",
        f"MrBayes: {status.get('mrbayes_status')}",
        f"MrBayes path: {build.get('path') if isinstance(build, Mapping) else 'not found'}",
        f"MrBayes version: {build.get('version') if isinstance(build, Mapping) else 'not found'}",
        f"mpicc: {compiler.get('path') if isinstance(compiler, Mapping) else 'not found'}",
        f"MPI launcher: {launcher.get('path') if isinstance(launcher, Mapping) else 'not found'}",
        f"MPI runtime: {launcher.get('family') if isinstance(launcher, Mapping) else 'not found'} {launcher.get('version') if isinstance(launcher, Mapping) else ''}".rstrip(),
        f"MPI pair: {mpi.get('reason') if isinstance(mpi, Mapping) else 'not found'}",
        f"MrBayes MPI verification: {status.get('mpi_verification')}",
    ]
    return "\n".join(lines)


def tools_cli(arguments: Sequence[str]) -> int:
    parser = argparse.ArgumentParser(prog="arkhe tools")
    sub = parser.add_subparsers(dest="command")
    sub.add_parser("status")
    install_manager = sub.add_parser(
        "install",
        help="show installation/configuration choices for external tools",
    )
    install_manager.add_argument("tool", nargs="?", choices=("mrbayes-mpi",))
    install_manager.add_argument("--mpicc")
    install_manager.add_argument("--launcher")
    install_manager.add_argument("--tool-root")
    install_manager.add_argument("--source-url", default=OFFICIAL_MRBAYES_SOURCE)
    install_manager.add_argument("--confirm", action="store_true")
    configure = sub.add_parser("configure-mrbayes")
    configure.add_argument("--mb", required=True)
    configure.add_argument("--mpicc", required=True)
    configure.add_argument("--launcher", required=True)
    configure.add_argument("--tool-root")
    install = sub.add_parser("install-mrbayes-mpi")
    install.add_argument("--mpicc", required=True)
    install.add_argument("--launcher", required=True)
    install.add_argument("--tool-root")
    install.add_argument("--source-url", default=OFFICIAL_MRBAYES_SOURCE)
    install.add_argument("--confirm", action="store_true")
    validate = sub.add_parser("validate-mrbayes")
    validate.add_argument("--mb")
    validate.add_argument("--mpicc")
    validate.add_argument("--launcher")
    validate.add_argument("--output-dir")
    validate.add_argument("--tool-root")
    options = parser.parse_args(list(arguments))
    if options.command in {None, "status"}:
        print(format_status(discover_mrbayes_status()))
        return 0
    if options.command == "install" and options.tool is None:
        print("ARKHE external tool manager")
        print("- Configure an existing executable: arkhe config set TOOL PATH")
        print("- Install MPI MrBayes: arkhe tools install mrbayes-mpi --mpicc PATH --launcher PATH --confirm")
        print("ARKHE never writes tools into site-packages.")
        return 0
    if options.command == "install":
        if not options.mpicc or not options.launcher:
            parser.error("mrbayes-mpi requires --mpicc and --launcher")
        options.command = "install-mrbayes-mpi"
    try:
        if options.command == "configure-mrbayes":
            value = configure_existing_mrbayes(
                options.mb, mpicc=options.mpicc, launcher=options.launcher, tool_root=options.tool_root
            )
        elif options.command == "install-mrbayes-mpi":
            value = install_mrbayes_mpi(
                mpicc=options.mpicc,
                launcher=options.launcher,
                tool_root=options.tool_root,
                source_url=options.source_url,
                confirmed=options.confirm,
            )
        else:
            status = discover_mrbayes_status(options.tool_root)
            selected = status.get("mrbayes")
            automatic_mb = (
                str(selected.get("path"))
                if isinstance(selected, Mapping) and selected.get("path")
                else ""
            )
            mrbayes = options.mb or automatic_mb
            if not mrbayes:
                raise MpiToolError(
                    "MrBayes was not found; configure it first or pass --mb PATH"
                )
            mpi = discover_mpi_environment(
                mpicc=options.mpicc,
                launcher=options.launcher,
            )
            if mpi.compiler is None or mpi.launcher is None:
                raise MpiToolError(
                    "A compatible MPI compiler and launcher were not found; "
                    "pass --mpicc PATH and --launcher PATH"
                )
            root = writable_tool_root(options.tool_root)
            validation_dir = (
                Path(options.output_dir).expanduser().resolve()
                if options.output_dir
                else root / "manifests" / "mrbayes_mpi_validation"
            )
            value = run_mpi_smoke_test(mrbayes, mpi, validation_dir)
            if not value.get("verified"):
                raise MpiToolError(
                    f"MPI smoke test failed; see {validation_dir / VALIDATION_NAME}"
                )
            config = {
                "schema_version": 1,
                "configured_at": now_iso(),
                "mrbayes": str(Path(mrbayes).expanduser().resolve()),
                "mpicc": mpi.compiler.path,
                "launcher": mpi.launcher.path,
                "validation_report": str(validation_dir / VALIDATION_NAME),
            }
            config_path = root / "manifests" / CONFIG_NAME
            config_path.parent.mkdir(parents=True, exist_ok=True)
            config_path.write_text(
                json.dumps(config, ensure_ascii=False, indent=2) + "\n",
                encoding="utf-8",
            )
            value["configuration_record"] = str(config_path)
        print(json.dumps(value, ensure_ascii=False, indent=2))
        return 0
    except MpiToolError as error:
        print(f"ARKHE: {error}", file=sys.stderr)
        return 2
