"""Catalogue benchmark: score `search` against MGnify's genome catalogues.

    python benchmark/catalogue_benchmark.py --out benchmark/catalogue_benchmark

The answer key is catalogue membership: a genome in the soil catalogue is a soil genome, whatever
its metadata says. MGnify's curators decided that, not this tool. A seeded random sample of genomes
is drawn from every prokaryote catalogue; each config that names an `mgnify_catalogue` then scores
all of them, so every config sees its own genomes (should be tier A or B) and everyone else's
(should not be).

Two parts of `search` are switched off for the run, both here and not in the package:
- MGnify study biomes (action 1). The catalogues were built from those studies, so that evidence
  is the answer key itself.
- The extra ENA genome query, which only adds records outside the sample.

Outputs, in --out: `testset.tsv` (the sample and its catalogue), `<config>.samples.tsv` (the
search output per config) and `scores.tsv`. A genome counts as a positive for a config when its
catalogue's biome lineage is the config's `catalogue_biome` or lies under it, so the three
rhizosphere catalogues are all positives for a rhizosphere config: host is not part of the test.
"""

import argparse
import csv
import io
import json
import random
import shutil
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import yaml

from biome_finder import search, survey
from biome_finder.clients import ena, http, mgnify
from biome_finder.constants import MGNIFY_API_V2, RECORD_COLUMNS
from biome_finder.log import info
from biome_finder.models import EnaSearch, EnaStudy, Response, SurveyRecord

TESTSET = ["genome", "catalogue", "truth_biome", "genome_type", "sample", "study", "tax_id", "scientific_name"]
SCORES = ["config", "target", "positives", "negatives", "accepted_true", "accepted_false", "curation_true"]
SCORES += ["curation_false", "excluded_true", "excluded_false", "precision", "recall", "decided"]


@dataclass(frozen=True)
class SampleTaxon:
    """A sample's organism (`sample`): the genome's reported taxon."""

    sample_accession: str
    secondary_sample_accession: str
    tax_id: str
    scientific_name: str

    @property
    def ids(self) -> list[str]:
        return [a for a in (self.sample_accession, self.secondary_sample_accession) if a]


def under(path: str, parent: str) -> bool:
    return path == parent or path.startswith(parent + ":")


def primary_study(accession: str) -> str:
    """A study's primary ID (PRJ…): the catalogues list secondary ones (ERP/SRP/DRP)."""
    if accession.startswith("PRJ") or not accession:
        return accession
    found = ena.search(EnaSearch("study", f'secondary_study_accession="{accession}"'), EnaStudy).data
    return found[0].study_accession if found else ""


def draw(per_catalogue: int, seed: int) -> list[dict[str, str]]:
    """`per_catalogue` genomes from each published prokaryote catalogue, one per sample."""
    rng = random.Random(seed)
    catalogues = json.loads(http.get(f"{MGNIFY_API_V2}/genomes/catalogues/", {"page_size": "100"}).data)["items"]
    rows = []
    for c in sorted(catalogues, key=lambda c: c["catalogue_id"]):
        if c["catalogue_type"] != "prokaryotes":
            continue
        url = c["ftp_url"].replace("http://", "https://").rstrip("/") + "/genomes-all_metadata.tsv"
        text = http.get(url).data
        if not text:
            info(f"{c['catalogue_id']}: no genome list at {url}, left out")
            continue
        genomes = [g for g in csv.DictReader(io.StringIO(text), delimiter="\t") if g["Sample_accession"]]
        one_per_sample = list({g["Sample_accession"]: g for g in sorted(genomes, key=lambda g: g["Genome"])}.values())
        for g in rng.sample(one_per_sample, min(per_catalogue, len(one_per_sample))):
            rows.append(
                {
                    "genome": g["Genome"],
                    "catalogue": c["catalogue_id"],
                    "truth_biome": c["biome"]["lineage"],
                    "genome_type": g["Genome_type"],
                    "sample": g["Sample_accession"],
                    "study": g["Study_accession"],
                }
            )
    taxa = {i: s for s in ena.samples({r["sample"] for r in rows}, SampleTaxon).data for i in s.ids}
    studies = {a: primary_study(a) for a in {r["study"] for r in rows}}
    kept = []
    for r in rows:
        if r["sample"] not in taxa or not studies[r["study"]]:
            info(f"{r['genome']}: sample {r['sample']} or study {r['study']} not in ENA, left out")
            continue
        s = taxa[r["sample"]]
        kept.append(r | {"sample": s.sample_accession, "study": studies[r["study"]], "tax_id": s.tax_id})
        kept[-1]["scientific_name"] = s.scientific_name
    return kept


def run_config(cfg_path: Path, test: list[dict[str, str]], out: Path) -> dict[str, str]:
    """`search` on the test genomes for one config: {genome: tier}."""
    name = yaml.safe_load(cfg_path.read_text())["name"]
    records = [
        SurveyRecord(
            data_type="mag" if t["genome_type"] == "MAG" else "isolate",
            accession=t["genome"],
            study_accession=t["study"],
            sample_accession=t["sample"],
            tax_id=t["tax_id"],
            scientific_name=t["scientific_name"],
        )
        for t in test
    ]
    survey.genome_samples([r for r in records if r.data_type == "mag"])
    work = out / "work" / name
    shutil.rmtree(work, ignore_errors=True)
    (work / "biomes" / name).mkdir(parents=True)
    survey.write_tsv(work / "biomes" / name / "records.tsv", RECORD_COLUMNS, records)
    (work / "survey.tsv").write_text("biome\tmetagenome_taxon\ttax_id\n")
    samples = out / f"{name}.samples.tsv"
    samples.unlink(missing_ok=True)
    search.run(str(cfg_path), work, samples)
    with open(samples, newline="") as f:
        return {r["record_accession"]: r["tier"] for r in csv.DictReader(f, delimiter="\t")}


def score(name: str, target: str, test: list[dict[str, str]], tiers: dict[str, str]) -> dict[str, object]:
    """Tiers A and B accept, C asks a curator, D excludes; against catalogue membership."""
    c = Counter()
    for t in test:
        verdict = {"A": "accepted", "B": "accepted", "C": "curation", "D": "excluded"}[tiers[t["genome"]]]
        c[verdict, under(t["truth_biome"], target)] += 1
    positives = sum(n for (_, truth), n in c.items() if truth)
    accepted = c["accepted", True] + c["accepted", False]
    return {
        "config": name,
        "target": target,
        "positives": positives,
        "negatives": len(test) - positives,
        **{f"{v}_{str(t).lower()}": c[v, t] for v in ("accepted", "curation", "excluded") for t in (True, False)},
        "precision": round(c["accepted", True] / accepted, 2) if accepted else "",
        "recall": round(c["accepted", True] / positives, 2) if positives else "",
        "decided": round(1 - (c["curation", True] + c["curation", False]) / len(test), 2),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--biomes", type=Path, default=Path("biomes"), help="folder of biome configs")
    ap.add_argument("--out", type=Path, default=Path("benchmark/catalogue_benchmark"))
    ap.add_argument("--per-catalogue", type=int, default=10)
    ap.add_argument("--seed", type=int, default=20261207)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    test = draw(args.per_catalogue, args.seed)
    with open(args.out / "testset.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=TESTSET, delimiter="\t")
        w.writeheader()
        w.writerows(test)
    info(f"{len(test)} genomes from {len({t['catalogue'] for t in test})} catalogues in {args.out / 'testset.tsv'}")

    search.mgnify.studies = lambda: Response(200, [])  # the answer key: see the module docstring
    search.ena.genomes = lambda query: Response(200, [])
    scores = []
    for path in sorted(args.biomes.glob("*.yaml")):
        cfg = yaml.safe_load(path.read_text())
        if cfg.get("kingdom") != "prokaryotes" or not cfg.get("mgnify_catalogue"):
            continue
        scores.append(score(cfg["name"], cfg["catalogue_biome"], test, run_config(path, test, args.out)))
    with open(args.out / "scores.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=SCORES, delimiter="\t")
        w.writeheader()
        w.writerows(scores)
    for s in scores:
        print("\t".join(f"{k}={v}" for k, v in s.items()))


if __name__ == "__main__":
    main()
