"""Plan the sources of LIS's federated Genome Context Viewer as gcv-docker-compose runs them.

GCV is one web app at https://<domain>/ over many databases, each a source with its own
API at /api/<id>/; a view's URL names the source of each gene and the sources it
compares. Each source in gcv.yml becomes an entry in instances.yaml, the inventory
gcv-docker-compose's gcvctl runs and builds the app's config from, and a load script in
data/<id>/docker-entrypoint-initdb.d/, which redis_loader runs while the source's Redis
is empty. Any member that can't be loaded unambiguously from published files fails the
build with its reasons.
"""

import functools
import os
import re
import shutil
from dataclasses import dataclass, field

import yaml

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
# Gene files merged into gene_models_main where published, so a view places every
# gene of an annotation; their genes have no family.
EXTRA_GENE_MODELS = ("noncoding", "low_quality_genes")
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
    ``extra_gene_gff_urls`` are merged after ``gene_gff_url`` into the one gene GFF3.
    """

    path: str
    genus: str
    species: str
    strain: str
    fai_url: str
    gene_gff_url: str
    gfa_url: str
    rename: tuple = None
    extra_gene_gff_urls: tuple = ()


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


def extra_gene_models(annotation, gene_models):
    """The annotation's published top-level EXTRA_GENE_MODELS GFF3s, in that order."""
    stem = gene_models.filename[: -len(".gene_models_main.gff3.gz")]
    by_path = {r.relative_path: r for r in annotation.data_files}
    names = (f"{stem}.{kind}.gff3.gz" for kind in EXTRA_GENE_MODELS)
    return [by_path[name] for name in names if name in by_path]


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
    gfa, extras = None, []
    if gene_models is not None:
        gfa, found = family_file(annotation, gene_models, family)
        problems.extend(found)
        extras = extra_gene_models(annotation, gene_models)
    genome, fai, found = genome_fai(index, annotation)
    problems.extend(found)
    rename = None
    if rename_chromosomes and genome is not None:
        old = genome.collection_key.split(".")[1]
        rename = (old, ".".join(annotation.collection_key.split(".")[1:3]))
    load = GcvLoad(
        path=path,
        genus=annotation.genus,
        species=annotation.species,
        strain=annotation.collection_key.split(".")[0],
        fai_url=fai.url(index.datastore_url) if fai else None,
        gene_gff_url=gene_models.url(index.datastore_url) if gene_models else None,
        gfa_url=gfa.url(index.datastore_url) if gfa else None,
        rename=rename,
        extra_gene_gff_urls=tuple(r.url(index.datastore_url) for r in extras),
    )
    problems.extend(shell_word_problems(load))
    return (None if problems else load), problems


def shell_word_problems(load):
    """Values of a load that the load script can't carry unquoted."""
    words = (load.genus, load.species, load.strain, *(load.rename or ()))
    urls = (load.fai_url, load.gene_gff_url, load.gfa_url, *load.extra_gene_gff_urls)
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
    lines = [
        f"echo {load.path}",
        f'python -u "$inputs" chromosomes \\\n  {load.fai_url} \\\n'
        f'  "$work/chromosomes.gff3"{rename}',
    ]
    gene_gff = load.gene_gff_url
    # redis_loader takes one gene GFF3 per call, so extra gene files are merged into it.
    if load.rename or load.extra_gene_gff_urls:
        sources = "".join(
            f"  {url} \\\n" for url in (load.gene_gff_url, *load.extra_gene_gff_urls)
        )
        lines.append(
            f'python -u "$inputs" genes \\\n{sources}  "$work/genes.gff3"{rename}'
        )
        gene_gff = '"$work/genes.gff3"'
    lines.append(
        "python -u -m redis_loader --load-type append gff \\\n"
        f"  --genus {load.genus} \\\n"
        f"  --species {load.species} \\\n"
        f"  --strain {load.strain} \\\n"
        '  --chromosome-gff "$work/chromosomes.gff3" \\\n'
        f"  --gene-gff {gene_gff} \\\n"
        f"  --gfa {load.gfa_url}"
    )
    return "\n".join(lines) + "\n"


def load_script(source):
    """10-load.sh, run by redis_loader's entrypoint while Redis is empty."""
    header = f"""#!/bin/sh
# {source.id}: {len(source.loads)} annotations, {source.family} families.
# Generated by lis-autocontent populate-gcv. redis_loader runs this only while Redis
# is empty, saving after each load.

set -o errexit -o pipefail

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
inputs=/docker-entrypoint-initdb.d/{INPUTS_SCRIPT}
"""
    return header + "".join(f"\n{load_command(load)}" for load in source.loads)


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
compares (`sources=`). Each annotation loads its `gene_models_main` genes, and those of
its {" and ".join(f"`{kind}`" for kind in EXTRA_GENE_MODELS)} GFF3s where published.

Merge `instances.yaml` into the checkout's inventory and copy `data/` into it, with
`DOMAIN={config["domain"]}` in its `.env`, then:

```console
./gcvctl load <source>      # build the source's database from the Data Store
./gcvctl up                 # serve every source at /api/<source>/, and the viewer
```

A source loaded here can be replaced by a released database: give its entry
`redis.url` and `redis.sha256`. A snapshot source is served from the database already
in `data/<source>/`, and its load script only records what a rebuild would load.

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
        write(f"{initdb}/{LOAD_SCRIPT}", load_script(source), 0o755)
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
