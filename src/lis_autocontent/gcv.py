"""Plan the sources of LIS's federated Genome Context Viewer as gcv-docker-compose runs them.

GCV is one web app at https://<domain>/ over many databases, each a source with its own
API at /api/<id>/; a view's URL names the source of each gene and the sources it
compares. Each source in gcv.yml becomes an entry in instances.yaml, the inventory
gcv-docker-compose's gcvctl runs and builds the app's config from, and a load script in
data/<id>/docker-entrypoint-initdb.d/, which redis_loader runs while the source's Redis
is empty. Beside it, inputs.expected lists the Data Store files the load reads, with
their CHECKSUMs' md5s, and the load records what it read in inputs.loaded, in the same
form (see gcv_inputs). Any member that can't be loaded unambiguously from published
files fails the build with its reasons.
"""

import functools
import hashlib
import os
import re
import shutil
from dataclasses import dataclass, field

import yaml

from . import gcv_inputs
from .datastore_files import STATUS_KNOWN

CONFIG_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "gcv.yml")
INPUTS_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "gcv_inputs.py")

TEMPLATE_URL = "https://github.com/legumeinfo/gcv-docker-compose/tree/{template}"
# The one web app, and a source's API behind it.
APP_URL = "https://{domain}/"
SERVICES_URL = "https://{domain}/api/{source}/"
# gcvctl's inventory, and its default for a source's load scripts.
INVENTORY = "instances.yaml"
INITDB = "data/{source}/docker-entrypoint-initdb.d"
LOAD_SCRIPT = "10-load.sh"
INPUTS_SCRIPT = "gcv_inputs.py"
# The files a load should read, and those it did, beside the load script.
EXPECTED_INPUTS = "inputs.expected"
LOADED_INPUTS = "inputs.loaded"
MD5 = re.compile(r"[0-9a-f]{32}")

# gcvctl's rule for an inventory key, which is also the source's API path segment.
SOURCE_ID = re.compile(r"[a-z0-9]+(?:-[a-z0-9]+)*")
RESERVED = {
    "all",
    "constructor",
    "prototype",
    "gcv-federation",
    "gcv-federation-portal",
    "gcv-proxy",
    "redis",
    "postgres",
}
SOURCE_KEYS = {"name", "family", "family_base", "snapshot", "members"}
# Words written into the load script unquoted.
SHELL_WORD = re.compile(r"[A-Za-z0-9._:/+=-]+")
FAMILY = re.compile(r"[A-Za-z0-9_.]+")
DURATION = re.compile(r"(?:[0-9]+(?:\.[0-9]+)?(?:ns|us|µs|ms|s|m|h))+")
DOMAIN = re.compile(r"[a-z0-9]([a-z0-9.-]*[a-z0-9])?(:[0-9]+)?")


class GcvError(Exception):
    """Raised when the requested sources can't all be built from published files."""


@dataclass
class GcvLoad:  # pylint: disable=too-many-instance-attributes
    """One redis_loader gff call: an annotation, its genome's sequences and families.

    ``rename`` is the (old, new) assembly token rewritten in every sequence name.
    ``md5s`` maps each URL the load reads to the md5 its CHECKSUM lists.
    """

    path: str
    genus: str
    species: str
    strain: str
    fai_url: str
    gene_gff_url: str
    gfa_url: str
    rename: tuple = None
    md5s: dict = field(default_factory=dict)


@dataclass
class GcvSource:  # pylint: disable=too-many-instance-attributes
    """One federated source: its database, its family base and what it loads, in order.

    A ``snapshot`` source is served from an existing database rather than built from
    its members, so what it holds is not known from them.
    """

    id: str
    name: str
    family: str
    family_base: str
    snapshot: bool = False
    start_period: str = None
    loads: list = field(default_factory=list)


def _member(entry):
    """(path, rename_chromosomes) from a members entry, a path or a mapping."""
    if isinstance(entry, str):
        return entry, False
    if isinstance(entry, dict) and isinstance(entry.get("path"), str):
        if set(entry) <= {"path", "rename_chromosomes"} and isinstance(
            entry.get("rename_chromosomes", False), bool
        ):
            return entry["path"], entry.get("rename_chromosomes", False)
    return None, False


def with_template(config, template):
    """``config`` with another gcv-docker-compose ref; GcvError if it can't be one."""
    if not SHELL_WORD.fullmatch(template):
        raise GcvError(
            f"template {template!r} must name a gcv-docker-compose tag or commit"
        )
    return {**config, "template": template}


def _source_problems(source_id, source):
    """Problems with one source's definition, before any lookup in the index."""
    where = f"source {source_id}"
    if not isinstance(source, dict):
        return [f"{where} must be a mapping"]
    problems = []
    if not (
        isinstance(source_id, str)
        and SOURCE_ID.fullmatch(source_id)
        and source_id not in RESERVED
    ):
        problems.append(
            f"{where}: an ID is lowercase words joined by -, and not "
            f"{', '.join(sorted(RESERVED))}"
        )
    unknown = set(source) - SOURCE_KEYS
    if unknown:
        problems.append(f"{where} has unknown keys {', '.join(sorted(unknown))}")
    if not (isinstance(source.get("name"), str) and source["name"].strip()):
        problems.append(f"{where} needs a name, as the viewer lists it")
    for key in ("family", "family_base"):
        if key in source or key == "family":
            if not (isinstance(source.get(key), str) and FAMILY.fullmatch(source[key])):
                problems.append(
                    f"{where} {key} must be a family name, such as legfed_v1_0"
                )
    if not isinstance(source.get("snapshot", False), bool):
        problems.append(f"{where} snapshot must be true or false")
    members = source.get("members")
    if not (isinstance(members, list) and members):
        problems.append(f"{where} needs a list of members")
    else:
        for entry in members:
            if _member(entry)[0] is None:
                problems.append(
                    f"{where} member {entry!r} is not a path or "
                    "{path, rename_chromosomes}"
                )
    return problems


@functools.lru_cache(maxsize=None)
def load_config(path=CONFIG_PATH):
    """gcv.yml, checked for shape; GcvError listing every problem."""
    try:
        with open(path, encoding="utf-8") as handle:
            config = yaml.safe_load(handle)
    except (OSError, yaml.YAMLError) as err:
        raise GcvError(f"cannot read {path}: {err}") from err
    config = config if isinstance(config, dict) else {}
    problems = []
    unknown = set(config) - {"template", "domain", "start_period", "sources"}
    if unknown:
        problems.append(f"unknown keys {', '.join(sorted(unknown))}")
    if not (
        isinstance(config.get("template"), str)
        and SHELL_WORD.fullmatch(config["template"])
    ):
        problems.append("template must name a gcv-docker-compose tag or commit")
    if not (
        isinstance(config.get("domain"), str) and DOMAIN.fullmatch(config["domain"])
    ):
        problems.append("domain must be the viewer's host, such as gcv2.legumeinfo.org")
    if "start_period" in config and not (
        isinstance(config["start_period"], str)
        and DURATION.fullmatch(config["start_period"])
    ):
        problems.append("start_period must be a duration, such as 120s")
    sources = config.get("sources")
    if not (isinstance(sources, dict) and sources):
        problems.append("sources must map each source ID to its definition")
        sources = {}
    for source_id, source in sources.items():
        problems.extend(_source_problems(source_id, source))
    if problems:
        raise GcvError(f"{path}: " + "\n".join(problems))
    return config


def _single(records, what):
    """(record, problems) for exactly one of ``records``."""
    if len(records) == 1:
        return records[0], []
    listed = f": {', '.join(r.relative_path for r in records)}" if records else ""
    return None, [f"it has {len(records)} {what}{listed}"]


def genome_fai(index, annotation):
    """(genome collection, .fai record, problems) for an annotation's assembly."""
    if len(annotation.derived_from) != 1:
        return None, None, ["it is not linked to a genome assembly"]
    genome = index.collections.get(
        f"{annotation.genus}/{annotation.species}/genomes/{annotation.derived_from[0]}"
    )
    if genome is None or not genome.files:
        return None, None, [f"its genome {annotation.derived_from[0]} has no CHECKSUM"]
    main, problems = _single(
        [
            r
            for r in genome.data_files
            if r.canonical_type == "genome_main"
            and r.extensions == "fna.gz"
            and "/" not in r.relative_path
        ],
        f"genome_main FASTA files in {genome.collection_key}",
    )
    if problems:
        return genome, None, problems
    fai = index.companion(main, ".fai")
    if fai is None:
        return (
            genome,
            None,
            [f"{genome.collection_key}'s CHECKSUM lists no {main.filename}.fai"],
        )
    return genome, fai, []


def family_file(annotation, gene_models, family):
    """(record, problems) for the annotation's one top-level family file of ``family``."""
    stem = gene_models.filename[: -len(".gene_models_main.gff3.gz")]
    pattern = re.compile(
        rf"{re.escape(stem)}\.{re.escape(family)}\.[A-Za-z0-9]+\.gfa\.tsv\.gz"
    )
    return _single(
        [r for r in annotation.data_files if pattern.fullmatch(r.relative_path)],
        f"{family} family files",
    )


def plan_load(index, path, family, rename_chromosomes):
    """(GcvLoad, problems) for one member annotation; the load is None on any problem."""
    annotation = index.collections.get(path)
    if annotation is None:
        return None, ["no such collection in the checkout"]
    if annotation.collection_type != "annotations":
        return None, ["it is not an annotation"]
    if not annotation.files or annotation.index_status != STATUS_KNOWN:
        return None, ["it has no CHECKSUM"]
    problems = []
    gene_models, found = _single(
        [
            r
            for r in annotation.data_files
            if r.canonical_type == "gene_models_main"
            and r.extensions == "gff3.gz"
            and "/" not in r.relative_path
        ],
        "gene_models_main GFF3 files",
    )
    problems.extend(found)
    gfa = None
    if gene_models is not None:
        gfa, found = family_file(annotation, gene_models, family)
        problems.extend(found)
    genome, fai, found = genome_fai(index, annotation)
    problems.extend(found)
    rename = None
    if rename_chromosomes and genome is not None:
        old = genome.collection_key.split(".")[1]
        rename = (old, ".".join(annotation.collection_key.split(".")[1:3]))
    read = [r for r in (fai, gene_models, gfa) if r is not None]
    load = GcvLoad(
        path=path,
        genus=annotation.genus,
        species=annotation.species,
        strain=annotation.collection_key.split(".")[0],
        fai_url=fai.url(index.datastore_url) if fai else None,
        gene_gff_url=gene_models.url(index.datastore_url) if gene_models else None,
        gfa_url=gfa.url(index.datastore_url) if gfa else None,
        rename=rename,
        md5s={r.url(index.datastore_url): (r.md5 or "").lower() for r in read},
    )
    problems.extend(shell_word_problems(load))
    problems.extend(
        f"its CHECKSUM lists {r.md5!r} for {r.filename}, which is not an md5"
        for r in read
        if not MD5.fullmatch((r.md5 or "").lower())
    )
    return (None if problems else load), problems


def shell_word_problems(load):
    """Values of a load that the load script can't carry unquoted."""
    words = (load.genus, load.species, load.strain, *(load.rename or ()))
    urls = (load.fai_url, load.gene_gff_url, load.gfa_url)
    return [
        f"{word!r} can't be written into a shell script unquoted"
        for word in (*words, *(url for url in urls if url))
        if not SHELL_WORD.fullmatch(word)
    ]


def collision_problems(index, members):
    """Members sharing an assembly whose chromosome names would collide."""
    by_genome = {}
    for path, rename_chromosomes in members:
        annotation = index.collections.get(path)
        if annotation is not None and len(annotation.derived_from) == 1:
            genome = (annotation.genus, annotation.species, annotation.derived_from[0])
            by_genome.setdefault(genome, []).append((path, rename_chromosomes))
    problems = []
    for (_, _, genome), sharing in sorted(by_genome.items()):
        if sum(not rename for _, rename in sharing) > 1:
            paths = ", ".join(path for path, _ in sharing)
            problems.append(
                f"{paths} share assembly {genome}; set rename_chromosomes on all but one"
            )
    return problems


def plan(index, config, ids=None):
    """GcvSource records for ``ids`` (default: all), in gcv.yml's order.

    Raises GcvError listing every problem with every member.
    """
    sources = config["sources"]
    ids = list(sources) if not ids else list(ids)
    problems = [f"no source {sid} in gcv.yml" for sid in ids if sid not in sources]
    planned = []
    for sid in (s for s in sources if s in ids):
        definition = sources[sid]
        members = [_member(entry) for entry in definition["members"]]
        source = GcvSource(
            id=sid,
            name=definition["name"],
            family=definition["family"],
            family_base=definition.get("family_base", definition["family"]),
            snapshot=definition.get("snapshot", False),
            start_period=config.get("start_period"),
        )
        seen = set()
        for path, rename_chromosomes in members:
            if path in seen:
                problems.append(f"{sid}: {path}: it is listed more than once")
                continue
            seen.add(path)
            load, reasons = plan_load(
                index, path, definition["family"], rename_chromosomes
            )
            problems.extend(f"{sid}: {path}: {reason}" for reason in reasons)
            if load is not None:
                source.loads.append(load)
        problems.extend(f"{sid}: {p}" for p in collision_problems(index, members))
        planned.append(source)
    if problems:
        raise GcvError("\n".join(problems))
    return planned


def inventory_entry(source):
    """The source's entry in gcvctl's instances.yaml.

    A built source's Redis starts empty, so redis_loader runs its load scripts; a
    snapshot source requires the database already in data/<id>/.
    """
    entry = {"name": source.name, "familyBase": source.family_base}
    redis = {"requireExisting": True} if source.snapshot else {}
    if source.start_period:
        redis["startPeriod"] = source.start_period
    if redis:
        entry["redis"] = redis
    return entry


def inventory(sources):
    """instances.yaml, gcvctl's inventory of the sources."""
    document = {"instances": {s.id: inventory_entry(s) for s in sources}}
    body = yaml.safe_dump(document, sort_keys=False, allow_unicode=True)
    return f"# Generated by lis-autocontent populate-gcv.\n{body}"


def load_command(load):
    """Shell lines that load one annotation."""
    rename = f" \\\n  --rename {' '.join(load.rename)}" if load.rename else ""
    record = ' \\\n  --record "$record"'
    # redis_loader matches family files by gene ID, so family files that list mRNAs are
    # rekeyed by gene, from the gene GFF3's mRNAs.
    lines = [
        f"echo {load.path}",
        f'python -u "$inputs" chromosomes \\\n  {load.fai_url} \\\n'
        f'  "$work/chromosomes.gff3"{rename}{record}',
        f'python -u "$inputs" genes \\\n  {load.gene_gff_url} \\\n'
        '  "$work/genes.gff3" \\\n'
        f'  --families {load.gfa_url} "$work/families.tsv"{rename}{record}',
        "python -u -m redis_loader --load-type append gff \\\n"
        f"  --genus {load.genus} \\\n"
        f"  --species {load.species} \\\n"
        f"  --strain {load.strain} \\\n"
        '  --chromosome-gff "$work/chromosomes.gff3" \\\n'
        '  --gene-gff "$work/genes.gff3" \\\n'
        '  --gfa "$work/families.tsv"',
    ]
    return "\n".join(lines) + "\n"


def load_script(source):
    """10-load.sh, run by redis_loader's entrypoint while Redis is empty."""
    header = f"""#!/bin/sh
# {source.id}: {len(source.loads)} annotations, {source.family} families.
# Generated by lis-autocontent populate-gcv. redis_loader runs this only while Redis
# is empty, saving after each load. {LOADED_INPUTS} records the md5 of each Data Store
# file read, in the form of {EXPECTED_INPUTS}, which has their CHECKSUMs' md5s.

set -o errexit -o pipefail

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
here=$(cd "$(dirname "$0")" && pwd)
inputs=$here/{INPUTS_SCRIPT}
record=$here/{LOADED_INPUTS}
python -u "$inputs" begin "$here/{EXPECTED_INPUTS}" "$record"
"""
    return header + "".join(f"\n{load_command(load)}" for load in source.loads)


def expected_inputs(source, config, script):
    """inputs.expected: how the source is built, then each file read, with its md5.

    The header names the template and digests the load script and gcv_inputs.py, so a
    change to any of them changes the record as a changed file does.
    """
    with open(INPUTS_PATH, "rb") as handle:
        inputs = hashlib.sha256(handle.read()).hexdigest()
    header = [
        f"template {config['template']}",
        f"load-script {hashlib.sha256(script.encode()).hexdigest()}",
        f"gcv-inputs {inputs}",
    ]
    files = [(md5, url) for load in source.loads for url, md5 in load.md5s.items()]
    return gcv_inputs.record_text(header, files)


def readme(sources, config):
    """README.md: how to use the tree, and what each source loads."""
    rows = "".join(
        f"| `{s.id}` | {s.name} | `/api/{s.id}/` | `{s.family_base}` | "
        + (f"snapshot ({len(s.loads)} listed)" if s.snapshot else str(len(s.loads)))
        + " |\n"
        for s in sources
    )
    template = config["template"]
    app = APP_URL.format(domain=config["domain"])
    return f"""# LIS GCV sources

Generated by `lis-autocontent populate-gcv` for gcv-docker-compose
[`{template}`]({TEMPLATE_URL.format(template=template)}).

The viewer is one web app, {app}, over every source in `instances.yaml`.
A view's URL names the source of each gene (`gene;<source>=<gene>`) and the sources it
compares (`sources=`).

Merge `instances.yaml` into the checkout's inventory and copy `data/` into it, with
`DOMAIN={config["domain"]}` in its `.env`, then:

```console
./gcvctl load <source>      # build the source's database from the Data Store
./gcvctl up                 # serve every source at /api/<source>/, and the viewer
```

Beside each load script, `{EXPECTED_INPUTS}` lists the Data Store files the load reads,
each with the md5 its CHECKSUM gives, after lines naming the template and digesting the
scripts. The load writes `{LOADED_INPUTS}` beside it in the same form, with the md5 of
each file as served. The two are equal unless the Data Store served a file unlike its
CHECKSUM, so the sha256 of `{LOADED_INPUTS}` identifies what the database was built
from, and a source needs building again when that of `{EXPECTED_INPUTS}` differs.

A source can be served from a built database instead of loading it here: give its entry
`redis.url`, and `redis.sha256` to pin that one database. A GitHub release asset given
without `sha256` is followed: from gcv-docker-compose 7880df7, `./gcvctl up <source>`
fetches it again whenever the digest GitHub records for it changes. A snapshot source
is served from the database already in `data/<source>/`, and its load script only
records what a rebuild would load.

| Source | Name | API | Family base | Annotations |
| --- | --- | --- | --- | --- |
{rows}"""


def render(sources, config, out_dir):
    """Write the inventory, every source's load scripts and README.md; returns the paths."""

    def write(relative, text, mode=0o644):
        path = os.path.join(out_dir, relative)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(text)
        os.chmod(path, mode)
        written.append(path)

    written = []
    write("README.md", readme(sources, config))
    write(INVENTORY, inventory(sources))
    for source in sources:
        initdb = INITDB.format(source=source.id)
        script = load_script(source)
        write(f"{initdb}/{LOAD_SCRIPT}", script, 0o755)
        write(f"{initdb}/{EXPECTED_INPUTS}", expected_inputs(source, config, script))
        inputs = os.path.join(out_dir, initdb, INPUTS_SCRIPT)
        shutil.copyfile(INPUTS_PATH, inputs)
        written.append(inputs)
    return written


def catalog_section(index, config, logger):
    """(gcv_sources, {annotation path: placements}) for the catalog.

    Every source is served by the one viewer at the domain. One is ok when every member
    resolves in this checkout, as populate-gcv would load it; otherwise, or when it is
    served from a snapshot, it is unavailable and places nothing, since what its
    database holds is then unknown.
    """
    domain = config["domain"]
    sources, placements = {}, {}
    for sid, definition in config["sources"].items():
        record = {
            "name": definition["name"],
            "family_base": definition.get("family_base", definition["family"]),
            "status": "unavailable",
            "url": APP_URL.format(domain=domain),
            "services": SERVICES_URL.format(domain=domain, source=sid),
        }
        sources[sid] = record
        if definition.get("snapshot", False):
            record["detail"] = (
                "served from an existing database, not built from gcv.yml's members"
            )
            logger.warning("GCV source %s is unavailable: a snapshot", sid)
            continue
        try:
            source = plan(index, config, [sid])[0]
        except GcvError as err:
            record["detail"] = str(err)
            logger.warning("GCV source %s is unavailable:\n%s", sid, err)
            continue
        record["status"] = "ok"
        for load in source.loads:
            placements.setdefault(load.path, []).append({"source": sid})
    return sources, placements
