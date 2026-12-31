"""populate-gcv: plan federated GCV sources from a checkout, validate them, render them.

The rendered tree is compared with tests/data/gcv/. After an intended change, run
`LIS_UPDATE_EXPECTED=1 pytest tests/test_gcv.py` and review the diff.
"""

import gzip
import hashlib
import logging
import os
import random
import subprocess
import sys

import pytest
import yaml

from lis_autocontent import gcv, gcv_inputs
from lis_autocontent.catalog import CatalogBuilder
from lis_autocontent.datastore_files import DatastoreIndex

EXPECTED = os.path.join(os.path.dirname(__file__), "data", "gcv")
UPDATING = bool(os.environ.get("LIS_UPDATE_EXPECTED"))
MD5 = "d41d8cd98f00b204e9800998ecf8427e"
URL = "https://data.legumeinfo.org"

SOY = "Glycine/max/annotations/Wm82.gnm4.ann1.T8TQ"
COWPEA_ANN1 = "Vigna/unguiculata/annotations/IT97K-499-35.gnm1.ann1.zb5D"
COWPEA_ANN2 = "Vigna/unguiculata/annotations/IT97K-499-35.gnm1.ann2.FD7K"


def _checksum(*names):
    return "".join(f"{MD5}  ./{name}\n" for name in names)


def _add_files(write, checkout, annotation, *names):
    """Append ``names`` to the annotation's CHECKSUM."""
    key = annotation.rsplit("/", 1)[1]
    checksum = os.path.join(checkout, annotation, f"CHECKSUM.{key}.md5")
    with open(checksum, encoding="utf-8") as handle:
        text = handle.read()
    write(checksum, text + _checksum(*names))


def _assembly(write, root, taxon, genome, annotations, fai=True):
    """A genome and its annotations, each with gene models and a legfed_v1_0 file."""
    species, abbrev = taxon
    base = os.path.join(root, species)
    fasta = f"{abbrev}.{genome}.genome_main.fna.gz"
    write(
        os.path.join(base, f"genomes/{genome}/CHECKSUM.{genome}.md5"),
        _checksum(fasta, *([fasta + ".fai"] if fai else [])),
    )
    for annotation in annotations:
        write(
            os.path.join(base, f"annotations/{annotation}/CHECKSUM.{annotation}.md5"),
            _checksum(
                f"{abbrev}.{annotation}.gene_models_main.gff3.gz",
                f"{abbrev}.{annotation}.legfed_v1_0.M65K.gfa.tsv.gz",
                f"{abbrev}.{annotation}.legume.fam3.VLMQ.gfa.tsv.gz",
            ),
        )


@pytest.fixture(name="checkout")
def fixture_checkout(tmp_path, write):
    """Soybean, and cowpea's two annotations of one assembly."""
    root = str(tmp_path / "datastore-metadata")
    _assembly(
        write, root, ("Glycine/max", "glyma"), "Wm82.gnm4.4PTR", ["Wm82.gnm4.ann1.T8TQ"]
    )
    _assembly(
        write,
        root,
        ("Vigna/unguiculata", "vigun"),
        "IT97K-499-35.gnm1.QnBW",
        ["IT97K-499-35.gnm1.ann1.zb5D", "IT97K-499-35.gnm1.ann2.FD7K"],
    )
    return root


def _config(tmp_path, sources, **top):
    """A gcv.yml with ``sources``, written and loaded."""
    config = {
        "template": "v2.7.0-c0",
        "domain": "localhost",
        "sources": sources,
        **top,
    }
    path = tmp_path / "gcv.yml"
    path.write_text(yaml.safe_dump(config, sort_keys=False))
    gcv.load_config.cache_clear()
    return gcv.load_config(str(path))


def _source(members, family="legfed_v1_0", name="A source", **keys):
    return {"name": name, "family": family, **keys, "members": members}


def _plan(checkout, config, ids=None):
    return gcv.plan(DatastoreIndex(checkout, datastore_url=URL).build(), config, ids)


def _problems(checkout, config):
    with pytest.raises(gcv.GcvError) as err:
        _plan(checkout, config)
    return str(err.value)


def test_a_member_loads_its_gene_models_families_and_genome_index(checkout, tmp_path):
    config = _config(tmp_path, {"glycine": _source([SOY])})
    (source,) = _plan(checkout, config)
    (load,) = source.loads
    assert (load.genus, load.species, load.strain) == ("Glycine", "max", "Wm82")
    assert load.fai_url == (
        f"{URL}/Glycine/max/genomes/Wm82.gnm4.4PTR/"
        "glyma.Wm82.gnm4.4PTR.genome_main.fna.gz.fai"
    )
    assert (
        load.gene_gff_url
        == f"{URL}/{SOY}/glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.gff3.gz"
    )
    assert (
        load.gfa_url
        == f"{URL}/{SOY}/glyma.Wm82.gnm4.ann1.T8TQ.legfed_v1_0.M65K.gfa.tsv.gz"
    )
    assert load.rename is None


def test_the_source_family_picks_the_family_file(checkout, tmp_path):
    config = _config(tmp_path, {"glycine-fam3": _source([SOY], family="legume.fam3")})
    (source,) = _plan(checkout, config)
    assert source.loads[0].gfa_url.endswith(".legume.fam3.VLMQ.gfa.tsv.gz")


def test_family_files_in_subdirectories_are_ignored(checkout, tmp_path, write):
    _add_files(
        write,
        checkout,
        SOY,
        "bad_gene/glyma.Wm82.gnm4.ann1.T8TQ.legfed_v1_0.M65K.gfa.tsv.gz",
    )
    config = _config(tmp_path, {"glycine": _source([SOY])})
    (source,) = _plan(checkout, config)
    assert "/bad_gene/" not in source.loads[0].gfa_url


def test_a_derived_gff3_beside_the_gene_models_is_not_taken_for_them(
    checkout, tmp_path, write
):
    _add_files(
        write,
        checkout,
        SOY,
        "glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.gcv_genes.gff3.gz",
    )
    config = _config(tmp_path, {"glycine": _source([SOY])})
    (source,) = _plan(checkout, config)
    assert source.loads[0].gene_gff_url.endswith(".T8TQ.gene_models_main.gff3.gz")


def test_a_genome_whose_checksum_lacks_its_fai_is_refused(tmp_path, write):
    root = str(tmp_path / "datastore-metadata")
    _assembly(
        write,
        root,
        ("Glycine/max", "glyma"),
        "Wm82.gnm4.4PTR",
        ["Wm82.gnm4.ann1.T8TQ"],
        fai=False,
    )
    config = _config(tmp_path, {"glycine": _source([SOY])})
    assert "lists no glyma.Wm82.gnm4.4PTR.genome_main.fna.gz.fai" in _problems(
        root, config
    )


def test_two_annotations_of_one_assembly_need_renamed_chromosomes(checkout, tmp_path):
    config = _config(tmp_path, {"lis": _source([COWPEA_ANN1, COWPEA_ANN2])})
    assert "share assembly IT97K-499-35.gnm1.QnBW" in _problems(checkout, config)


def test_renamed_chromosomes_carry_the_annotation_version(checkout, tmp_path):
    members = [{"path": COWPEA_ANN1, "rename_chromosomes": True}, COWPEA_ANN2]
    config = _config(tmp_path, {"lis": _source(members)})
    (source,) = _plan(checkout, config)
    assert [load.rename for load in source.loads] == [("gnm1", "gnm1.ann1"), None]


def test_every_problem_is_reported_at_once(checkout, tmp_path):
    members = [SOY, SOY, "Glycine/max/annotations/Absent.gnm1.ann1.XXXX"]
    config = _config(tmp_path, {"glycine": _source(members, family="legfed_v9")})
    problems = _problems(checkout, config)
    assert "listed more than once" in problems
    assert "no such collection" in problems
    assert "0 legfed_v9 family files" in problems


def test_only_the_named_sources_are_planned(checkout, tmp_path):
    config = _config(
        tmp_path,
        {"glycine": _source([SOY]), "lis": _source([COWPEA_ANN2])},
    )
    assert [s.id for s in _plan(checkout, config, ["lis"])] == ["lis"]
    with pytest.raises(gcv.GcvError, match="no source vigna"):
        _plan(checkout, config, ["vigna"])


def test_the_config_refuses_ids_gcvctl_cannot_route(tmp_path):
    for sid in ("Glycine", "lis_fam3", "lis-", "proxy-", "all", "redis"):
        with pytest.raises(gcv.GcvError, match="lowercase words joined by -"):
            _config(tmp_path, {sid: _source([SOY])})


def test_the_config_refuses_the_per_instance_keys_of_old(tmp_path):
    with pytest.raises(gcv.GcvError, match="unknown keys profile"):
        _config(tmp_path, {"lis": {**_source([SOY]), "profile": "all"}})
    with pytest.raises(gcv.GcvError, match="unknown keys env"):
        _config(tmp_path, {"lis": _source([SOY])}, env={"DOMAIN": "localhost"})
    with pytest.raises(gcv.GcvError, match="needs a name"):
        _config(tmp_path, {"lis": {"family": "legfed_v1_0", "members": [SOY]}})


def test_the_packaged_config_is_valid():
    sources = gcv.load_config()["sources"]
    assert {"lis", "lis-fam3", "glycine", "glycine-fam3"} <= set(sources)
    assert sources["lis-fam3"]["family_base"] == "Legume.fam3"


def test_the_family_base_defaults_to_the_family(checkout, tmp_path):
    config = _config(
        tmp_path,
        {
            "glycine": _source([SOY]),
            "glycine-fam3": _source(
                [SOY], family="legume.fam3", family_base="Legume.fam3"
            ),
        },
    )
    assert [s.family_base for s in _plan(checkout, config)] == [
        "legfed_v1_0",
        "Legume.fam3",
    ]


def test_each_source_is_an_inventory_entry_gcvctl_reads(checkout, tmp_path):
    config = _config(
        tmp_path,
        {
            "lis": _source([SOY], name="LIS"),
            "lis-fam3": _source(
                [SOY],
                name="LIS fam3",
                family="legume.fam3",
                family_base="Legume.fam3",
                snapshot=True,
            ),
        },
        start_period="120s",
    )
    document = yaml.safe_load(gcv.inventory(_plan(checkout, config)))
    assert document == {
        "instances": {
            "lis": {
                "name": "LIS",
                "familyBase": "legfed_v1_0",
                "redis": {"startPeriod": "120s"},
            },
            "lis-fam3": {
                "name": "LIS fam3",
                "familyBase": "Legume.fam3",
                "redis": {"requireExisting": True, "startPeriod": "120s"},
            },
        }
    }


def test_the_rendered_tree_matches_the_reference(checkout, tmp_path):
    members = [{"path": COWPEA_ANN1, "rename_chromosomes": True}, COWPEA_ANN2]
    config = _config(
        tmp_path,
        {
            "glycine": _source([SOY], name="Glycine"),
            "lis": _source(members, name="LIS"),
        },
        start_period="120s",
    )
    out = tmp_path / "gcv"
    written = gcv.render(_plan(checkout, config), config, str(out))
    for path in written:
        relative = os.path.relpath(path, out)
        with open(path, encoding="utf-8") as handle:
            text = handle.read()
        if relative.endswith(gcv.INPUTS_SCRIPT):
            with open(gcv.INPUTS_PATH, encoding="utf-8") as handle:
                assert text == handle.read()
            continue
        expected = os.path.join(EXPECTED, relative)
        if UPDATING:
            os.makedirs(os.path.dirname(expected), exist_ok=True)
            with open(expected, "w", encoding="utf-8") as handle:
                handle.write(text)
        with open(expected, encoding="utf-8") as handle:
            assert text == handle.read(), relative
    assert os.access(out / "data/lis/docker-entrypoint-initdb.d/10-load.sh", os.X_OK)
    assert not any(path.endswith((".env", "config.json")) for path in written)


def _local_store(checkout, tmp_path, config):
    """Sources planned against Data Store files on disk, empty as their CHECKSUMs say."""
    index = DatastoreIndex(checkout, datastore_url=str(tmp_path / "store")).build()
    sources = gcv.plan(index, config)
    for url in (url for s in sources for load in s.loads for url in load.md5s):
        os.makedirs(os.path.dirname(url), exist_ok=True)
        with open(url, "wb"):
            pass
    return sources


def _run_load(tmp_path, sources, config):
    """Render the sources and run the first one's load script, as redis_loader does,
    with a redis_loader that loads nothing. Returns the run and the scripts' directory.
    """
    gcv.render(sources, config, str(tmp_path / "gcv"))
    initdb = tmp_path / "gcv" / gcv.INITDB.format(source=sources[0].id)
    stub = tmp_path / "stub"
    (stub / "redis_loader").mkdir(parents=True)
    (stub / "redis_loader" / "__init__.py").write_text("")
    (stub / "redis_loader" / "__main__.py").write_text("")
    (stub / "python").write_text(f'#!/bin/sh\nexec "{sys.executable}" "$@"\n')
    (stub / "python").chmod(0o755)
    env = {
        **os.environ,
        "PATH": f"{stub}{os.pathsep}{os.environ['PATH']}",
        "PYTHONPATH": str(stub),
    }
    run = subprocess.run(
        ["sh", gcv.LOAD_SCRIPT],
        cwd=initdb,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    return run, initdb


def test_a_load_of_the_files_the_checksums_describe_records_the_expected_inputs(
    checkout, tmp_path
):
    members = [{"path": COWPEA_ANN1, "rename_chromosomes": True}, COWPEA_ANN2]
    config = _config(tmp_path, {"lis": _source(members)})
    sources = _local_store(checkout, tmp_path, config)
    initdb = tmp_path / "gcv" / gcv.INITDB.format(source="lis")
    # A record left by an earlier load is started anew.
    initdb.mkdir(parents=True)
    (initdb / gcv.LOADED_INPUTS).write_text(f"{MD5} elsewhere\n")
    run, initdb = _run_load(tmp_path, sources, config)
    assert run.returncode == 0, run.stderr
    loaded = (initdb / gcv.LOADED_INPUTS).read_text()
    assert loaded == (initdb / gcv.EXPECTED_INPUTS).read_text()
    assert len(loaded.splitlines()) == 3 + 5  # the shared .fai once


def test_a_file_unlike_its_checksum_is_recorded_as_served_and_loads(checkout, tmp_path):
    config = _config(tmp_path, {"glycine": _source([SOY])})
    sources = _local_store(checkout, tmp_path, config)
    gff = sources[0].loads[0].gene_gff_url
    served = gzip.compress(b"##gff-version 3\n")
    with open(gff, "wb") as handle:
        handle.write(served)
    run, initdb = _run_load(tmp_path, sources, config)
    assert run.returncode == 0, run.stderr
    expected = set((initdb / gcv.EXPECTED_INPUTS).read_text().splitlines())
    loaded = set((initdb / gcv.LOADED_INPUTS).read_text().splitlines())
    assert expected ^ loaded == {
        f"{MD5} {gff}",
        f"{hashlib.md5(served).hexdigest()} {gff}",
    }


def test_another_template_is_named_in_the_readme_and_the_expected_inputs(
    checkout, tmp_path
):
    config = gcv.with_template(_config(tmp_path, {"glycine": _source([SOY])}), "v9.9.9")
    gcv.render(_plan(checkout, config), config, str(tmp_path / "gcv"))
    initdb = tmp_path / "gcv" / gcv.INITDB.format(source="glycine")
    expected = (initdb / gcv.EXPECTED_INPUTS).read_text()
    assert expected.splitlines()[0] == "template v9.9.9"
    assert "/tree/v9.9.9)" in (tmp_path / "gcv" / "README.md").read_text()
    with pytest.raises(gcv.GcvError, match="must name"):
        gcv.with_template(config, "v1; rm -rf /")


def test_a_checksum_md5_that_is_not_one_is_refused(checkout, tmp_path, write):
    name = "glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.gff3.gz"
    write(
        os.path.join(checkout, SOY, "CHECKSUM.Wm82.gnm4.ann1.T8TQ.md5"),
        f"md5sum  ./{name}\n"
        + _checksum("glyma.Wm82.gnm4.ann1.T8TQ.legfed_v1_0.M65K.gfa.tsv.gz"),
    )
    config = _config(tmp_path, {"glycine": _source([SOY])})
    problems = _problems(checkout, config)
    assert f"its CHECKSUM lists 'md5sum' for {name}, which is not an md5" in problems


def _catalog(checkout, config):
    index = DatastoreIndex(checkout, datastore_url=URL).build()
    return gcv.catalog_section(index, config, logging.getLogger("test"))


def test_the_catalog_places_each_annotation_a_source_loads(checkout, tmp_path):
    members = [{"path": COWPEA_ANN1, "rename_chromosomes": True}, COWPEA_ANN2]
    config = _config(tmp_path, {"vigna": _source(members, name="Vigna")})
    sources, placements = _catalog(checkout, config)
    assert sources == {
        "vigna": {
            "name": "Vigna",
            "family_base": "legfed_v1_0",
            "status": "ok",
            "url": "https://localhost/",
            "services": "https://localhost/api/vigna/",
        }
    }
    placed = [{"source": "vigna"}]
    assert placements == {COWPEA_ANN1: placed, COWPEA_ANN2: placed}


def test_a_source_that_cannot_be_planned_is_unavailable_and_places_nothing(
    checkout, tmp_path
):
    absent = "Glycine/max/annotations/Absent.gnm1.ann1.XXXX"
    config = _config(
        tmp_path,
        {"glycine": _source([SOY, absent]), "vigna": _source([COWPEA_ANN2])},
    )
    sources, placements = _catalog(checkout, config)
    assert sources["glycine"]["status"] == "unavailable"
    assert "no such collection" in sources["glycine"]["detail"]
    assert sources["vigna"]["status"] == "ok"
    assert list(placements) == [COWPEA_ANN2]


def test_a_snapshot_source_is_unavailable_and_places_nothing(checkout, tmp_path):
    config = _config(
        tmp_path,
        {"lis-fam3": _source([SOY], snapshot=True), "lis": _source([SOY])},
    )
    sources, placements = _catalog(checkout, config)
    assert sources["lis-fam3"]["status"] == "unavailable"
    assert "existing database" in sources["lis-fam3"]["detail"]
    assert placements == {SOY: [{"source": "lis"}]}


def test_the_catalog_records_gcv_only_when_given_a_gcv_yml(checkout, tmp_path):
    _config(tmp_path, {"glycine": _source([SOY])})
    document = CatalogBuilder(checkout, gcv_config=str(tmp_path / "gcv.yml")).build()
    assert document["gcv_sources"]["glycine"]["status"] == "ok"
    assert "gcv_instances" not in document
    soy = next(c for c in document["collections"] if c["path"] == SOY)
    assert soy["gcv"] == [{"source": "glycine"}]
    document = CatalogBuilder(checkout).build()
    assert "gcv_sources" not in document
    assert all("gcv" not in c for c in document["collections"])


def test_an_unreadable_gcv_yml_leaves_gcv_out_of_the_catalog(checkout, tmp_path):
    bad = tmp_path / "bad.yml"
    bad.write_text("sources: [")
    document = CatalogBuilder(checkout, gcv_config=str(bad)).build()
    assert "gcv_sources" not in document


def test_chromosomes_span_each_fai_sequence(tmp_path):
    fai = tmp_path / "genome.fna.gz.fai"
    fai.write_text(
        "glyma.Wm82.gnm4.Gm01\t56831624\t52\t60\t61\nscaf;1\t1000\t0\t60\t61\n"
    )
    out = tmp_path / "chromosomes.gff3"
    gcv_inputs.main(["chromosomes", str(fai), str(out)])
    assert out.read_text().splitlines() == [
        "##gff-version 3",
        "glyma.Wm82.gnm4.Gm01\t.\tchromosome\t1\t56831624\t.\t.\t.\t"
        "ID=glyma.Wm82.gnm4.Gm01;Name=glyma.Wm82.gnm4.Gm01",
        "scaf;1\t.\tchromosome\t1\t1000\t.\t.\t.\tID=scaf%3B1;Name=scaf%3B1",
    ]


def test_genes_are_renamed_and_read_up_to_any_fasta(tmp_path):
    gff = tmp_path / "genes.gff3.gz"
    rows = [
        "##gff-version 3",
        "vigun.IT97K-499-35.gnm1.Vu01\tsrc\tgene\t1\t9\t.\t+\t.\tID=g1",
        "vigun.IT97K-499-35.gnm1.Vu01\tsrc\tmRNA\t1\t9\t.\t+\t.\tID=t1;Parent=g1",
        "##FASTA",
        "vigun.IT97K-499-35.gnm1.Vu01\tsrc\tgene\t1\t9\t.\t+\t.\tID=g2",
    ]
    with gzip.open(gff, "wt") as handle:
        handle.write("\n".join(rows) + "\n")
    out = tmp_path / "genes.gff3"
    gcv_inputs.main(["genes", str(gff), str(out), "--rename", "gnm1", "gnm1.ann1"])
    assert out.read_text().splitlines() == [
        "##gff-version 3",
        "vigun.IT97K-499-35.gnm1.ann1.Vu01\tsrc\tgene\t1\t9\t.\t+\t.\tID=g1",
    ]


def test_a_sequence_without_the_renamed_token_fails_without_writing(tmp_path):
    fai = tmp_path / "genome.fna.gz.fai"
    fai.write_text("vigun.IT97K-499-35.gnm1.Vu01\t10\nunplaced\t5\n")
    out = tmp_path / "chromosomes.gff3"
    with pytest.raises(SystemExit, match="unplaced has no .gnm1."):
        gcv_inputs.main(["chromosomes", str(fai), str(out), "--rename", "gnm1", "x"])
    assert not out.exists()


def test_a_family_file_listing_mrnas_is_keyed_by_their_genes(tmp_path):
    seqid = "lupal.Amiga.gnm1.Chr01"
    gff = tmp_path / "genes.gff3"
    gff.write_text(
        f"{seqid}\tsrc\tgene\t1\t90\t.\t+\t.\tID=gene%3AL1\n"
        f"{seqid}\tsrc\tmRNA\t1\t90\t.\t+\t.\tID=mRNA%3AL1.1;Parent=gene%3AL1\n"
        f"{seqid}\tsrc\tgene\t100\t190\t.\t+\t.\tID=g2\n"
    )
    families = tmp_path / "families.gfa.tsv.gz"
    with gzip.open(families, "wt") as handle:
        handle.write(
            "#gene\tfamily\tprotein\n"
            "mRNA:L1.1\tLegume.fam3.00001\tmRNA:L1\n"
            "g2\tLegume.fam3.00002\tg2.1\n"
            "elsewhere.1\tLegume.fam3.00003\telsewhere\n"
        )
    out = tmp_path / "families.tsv"
    gcv_inputs.main(
        ["genes", str(gff), str(tmp_path / "genes.out.gff3")]
        + ["--families", str(families), str(out)]
    )
    assert out.read_text().splitlines() == [
        "#gene\tfamily\tprotein",
        "gene:L1\tLegume.fam3.00001\tmRNA:L1",
        "g2\tLegume.fam3.00002\tg2.1",
        "elsewhere.1\tLegume.fam3.00003\telsewhere",
    ]


def test_the_record_has_the_md5_of_the_whole_file_as_served(tmp_path):
    """Reading stops at ##FASTA, but the md5 covers the file, compressed as served."""
    bases = "".join(random.Random(0).choices("ACGT", k=2_000_000))
    text = f"##gff-version 3\n##FASTA\n>Gm01\n{bases}\n"
    gff = tmp_path / "genes.gff3.gz"
    gff.write_bytes(gzip.compress(text.encode()))
    record = tmp_path / "inputs.loaded"
    gcv_inputs.main(["begin", str(tmp_path / "absent"), str(record)])
    gcv_inputs.main(
        ["genes", str(gff), str(tmp_path / "out.gff3"), "--record", str(record)]
    )
    md5 = hashlib.md5(gff.read_bytes()).hexdigest()
    assert record.read_text() == f"{md5} {gff}\n"


def test_a_record_that_cannot_be_written_never_fails_the_load(tmp_path, capsys):
    fai = tmp_path / "genome.fna.gz.fai"
    fai.write_text("Gm01\t10\n")
    out = tmp_path / "chromosomes.gff3"
    record = tmp_path / "missing" / "inputs.loaded"
    gcv_inputs.main(["chromosomes", str(fai), str(out), "--record", str(record)])
    assert out.read_text().startswith("##gff-version 3")
    assert "nothing recorded" in capsys.readouterr().err
