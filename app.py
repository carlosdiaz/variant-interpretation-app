import asyncio
import json
from pathlib import Path

import httpx
from flask import Flask, jsonify, render_template, request


app = Flask(__name__)
HPO_GENE_MAP = json.loads(Path("data/hpo_genes.json").read_text())


def parse_frequency(payload):
    variant = payload.get("data", {}).get("variant")
    if not variant:
        return None
    for key in ("exome", "genome", "joint"):
        af = variant.get(key, {}).get("af") if isinstance(variant.get(key), dict) else None
        if af is not None:
            return af
    return None


async def get_frequency(variant, client):
    query = """
    query Variant($variantId: String!, $dataset: DatasetId!) {
      variant(variantId: $variantId, dataset: $dataset) {
        exome { af }
        genome { af }
        joint { af }
      }
    }
    """
    variant_id = f"{variant['chrom']}-{variant['pos']}-{variant['ref']}-{variant['alt']}"
    try:
        response = await client.get(
            "https://gnomad.broadinstitute.org/api/",
            params={
                "query": query,
                "variables": json.dumps({"variantId": variant_id, "dataset": "gnomad_r4"}),
            },
            timeout=5,
        )
        response.raise_for_status()
        return parse_frequency(response.json())
    except Exception:
        return None


async def get_clinvar(variant, client):
    term = f"{variant['gene']}[gene] AND {variant['chrom']}[chr] AND {variant['pos']}[chrpos]"
    try:
        search = await client.get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
            params={"db": "clinvar", "term": term, "retmode": "json", "retmax": 1},
            timeout=5,
        )
        search.raise_for_status()
        ids = search.json().get("esearchresult", {}).get("idlist", [])
        if not ids:
            return None

        summary = await client.get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
            params={"db": "clinvar", "id": ids[0], "retmode": "json"},
            timeout=5,
        )
        summary.raise_for_status()
        result = summary.json().get("result", {}).get(ids[0], {})
        return result.get("clinical_significance") or result.get("germline_classification", {}).get("description")
    except Exception:
        return None


def normalize_variant(raw):
    return {
        "gene": raw.get("gene", "").upper().strip(),
        "chrom": str(raw.get("chrom", "")).replace("chr", "").strip(),
        "pos": str(raw.get("pos", "")).strip(),
        "ref": raw.get("ref", "").upper().strip(),
        "alt": raw.get("alt", "").upper().strip(),
    }


def score_variant(variant, hpo_top_genes):
    score = 0
    reasons = []
    classification = (variant.get("classification") or "").lower()
    frequency = variant.get("frequency")

    if "pathogenic" in classification:
        score += 3
        reasons.append("ClinVar reports pathogenic significance")
    if frequency is None or frequency < 0.001:
        score += 2
        reasons.append("rare or absent in gnomAD")
    elif frequency > 0.01:
        score -= 2
        reasons.append("common in gnomAD")
    if variant["gene"] in hpo_top_genes:
        score += 1
        reasons.append("gene is highly associated with submitted HPO terms")

    variant["score"] = score
    variant["rationale"] = "; ".join(reasons) if reasons else "No prioritizing evidence found"
    return variant


async def annotate_variants(variants, hpo_top_genes):
    async with httpx.AsyncClient() as client:
        annotated = []
        for variant in variants:
            frequency, classification = await asyncio.gather(
                get_frequency(variant, client),
                get_clinvar(variant, client),
            )
            variant["frequency"] = frequency
            variant["classification"] = classification
            annotated.append(score_variant(variant, hpo_top_genes))
        return sorted(annotated, key=lambda item: item["score"], reverse=True)


@app.get("/")
def index():
    return render_template("index.html")


@app.post("/analyze")
def analyze():
    payload = request.get_json(silent=True) or {}
    hpo_terms = [term.strip() for term in payload.get("hpo_terms", []) if term.strip()]
    variants = [normalize_variant(item) for item in payload.get("variants", [])]

    candidate_genes = []
    for term in hpo_terms:
        candidate_genes.extend(HPO_GENE_MAP.get(term, []))
    allowed_genes = set(candidate_genes)
    hpo_top_genes = set(candidate_genes[:5])

    filtered = [
        variant for variant in variants
        if all(variant.values()) and variant["gene"] in allowed_genes
    ]
    return jsonify(asyncio.run(annotate_variants(filtered, hpo_top_genes)))


if __name__ == "__main__":
    app.run(debug=True)
