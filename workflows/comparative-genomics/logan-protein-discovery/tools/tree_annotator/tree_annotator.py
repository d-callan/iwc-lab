#!/usr/bin/env python3
"""Render an annotated phylogenetic tree as a self-contained interactive HTML page.

Inputs are a Newick tree plus tabular per-sequence annotations produced upstream
in the workflow (alignment statistics relative to the query seed, best reference
database hit, and Pfam domain assignments). The tool computes novelty
classifications here rather than in workflow awk steps, because the comparison
of each candidate's domain complement against the seed's domains is relational
logic that is fragile and opaque when expressed as a chain of text-processing
tool steps.

Novelty classes (reference database, e.g. UniProt):
  in-reference           best hit >= 98% identity  (essentially already known)
  known-family-variant   60-98% identity           (new variant of a known protein)
  distant-reference-match < 60% identity           (only distant homologs known)
  no-reference-hit       no hit at all             (nothing similar in the reference)

The percent thresholds are working conventions, not universal constants; they
are exposed as command line options so the wrapping tool can surface them.
"""
import argparse
import html
import json
import sys


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--tree", required=True, help="Newick tree file")
    p.add_argument("--annotation", required=True,
                   help="TSV: orf_id, seed, fident, alnlen, evalue, bits, sra_accession, ref_acc, ref_pident")
    p.add_argument("--domains", required=True,
                   help="Long-form TSV: sequence id, Pfam/domain name (may be empty file)")
    p.add_argument("--html-out", required=True)
    p.add_argument("--table-out", required=True,
                   help="Augmented annotation table with domain and novelty columns")
    p.add_argument("--known-threshold", type=float, default=98.0)
    p.add_argument("--variant-threshold", type=float, default=60.0)
    p.add_argument("--title", default="Logan protein discovery tree")
    return p.parse_args()


def load_annotation(path):
    rows = {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 9:
                continue
            if f[0] == "orf_id":  # header
                continue
            rows[f[0]] = {
                "seed": f[1],
                "fident": float(f[2]) if f[2] not in ("", "NA") else None,
                "alnlen": int(float(f[3])) if f[3] not in ("", "NA") else None,
                "evalue": f[4],
                "bits": f[5],
                "sra_accession": f[6],
                "ref_acc": f[7] if f[7] not in ("", "0", "NA") else "",
                "ref_pident": float(f[8]) if f[8] not in ("", "0", "NA") else 0.0,
            }
    return rows


def load_domains(path):
    """Return dict seq id -> ordered list of unique domain names."""
    doms = {}
    try:
        with open(path) as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line or line.startswith("#"):
                    continue
                f = line.split("\t")
                if len(f) < 2 or f[0] == "query_name":
                    continue
                lst = doms.setdefault(f[0], [])
                if f[1] not in lst:
                    lst.append(f[1])
    except FileNotFoundError:
        pass
    return doms


def classify(ref_acc, ref_pident, known_thr, variant_thr):
    if not ref_acc:
        return "no-reference-hit"
    if ref_pident >= known_thr:
        return "in-reference"
    if ref_pident >= variant_thr:
        return "known-family-variant"
    return "distant-reference-match"


def main():
    args = parse_args()
    newick = open(args.tree).read().strip()
    ann = load_annotation(args.annotation)
    doms = load_domains(args.domains)

    seeds = sorted({v["seed"] for v in ann.values() if v["seed"]})
    seed_doms = set()
    for s in seeds:
        seed_doms.update(doms.get(s, []))

    # augmented table: every annotated sequence, with domain + novelty columns
    out_cols = ["seq_id", "seed", "fident_to_seed", "alnlen", "evalue", "bits",
                "sra_accession", "ref_acc", "ref_pident", "novelty_class",
                "domains", "n_domains", "novel_domains", "domain_novel"]
    table_rows = ["\t".join(out_cols)]
    tips = {}
    for seq_id, v in sorted(ann.items()):
        d = doms.get(seq_id, [])
        novel = [x for x in d if x not in seed_doms]
        nclass = classify(v["ref_acc"], v["ref_pident"],
                          args.known_threshold, args.variant_threshold)
        tips[seq_id] = {
            "seed": v["seed"], "fident": v["fident"], "alnlen": v["alnlen"],
            "evalue": v["evalue"], "bits": v["bits"], "sra": v["sra_accession"],
            "ref_acc": v["ref_acc"], "ref_pident": v["ref_pident"],
            "novelty_class": nclass, "domains": d, "novel_domains": novel,
        }
        table_rows.append("\t".join([
            seq_id, v["seed"],
            "%.3f" % v["fident"] if v["fident"] is not None else "NA",
            str(v["alnlen"] or "NA"), v["evalue"], v["bits"], v["sra_accession"],
            v["ref_acc"] or "none", "%.1f" % v["ref_pident"], nclass,
            ",".join(d) or "none", str(len(d)),
            ",".join(novel) or "none", "yes" if novel else "no",
        ]))

    with open(args.table_out, "w") as fh:
        fh.write("\n".join(table_rows) + "\n")

    payload = {
        "newick": newick,
        "tips": tips,
        "seeds": seeds,
        "title": args.title,
    }
    page = HTML_TEMPLATE.replace("__PAYLOAD__", json.dumps(payload))
    page = page.replace("__TITLE__", html.escape(args.title))
    with open(args.html_out, "w") as fh:
        fh.write(page)


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>__TITLE__</title>
<style>
  body { font-family: -apple-system, 'Segoe UI', Roboto, sans-serif; margin: 0; background: #fafafa; }
  #header { padding: 10px 16px; background: #fff; border-bottom: 1px solid #ddd; position: sticky; top: 0; z-index: 5; }
  #header h1 { font-size: 16px; margin: 0 0 6px 0; }
  .ctrl { display: inline-block; margin-right: 18px; font-size: 12px; color: #444; }
  .ctrl select, .ctrl input { font-size: 12px; padding: 2px 4px; }
  #legend { font-size: 11px; color: #555; margin-top: 4px; }
  .sw { display: inline-block; width: 10px; height: 10px; border-radius: 50%; margin: 0 4px 0 10px; vertical-align: -1px; }
  #wrap { overflow: auto; height: calc(100vh - 96px); background: #fff; }
  svg text { font-family: 'SF Mono', Menlo, monospace; }
  #tooltip { position: fixed; display: none; background: rgba(20,20,30,.93); color: #eee;
             font-size: 11px; padding: 8px 10px; border-radius: 6px; max-width: 380px;
             pointer-events: none; z-index: 10; line-height: 1.5; white-space: pre-wrap; }
  .tip-dot { cursor: default; }
</style>
</head>
<body>
<div id="header">
  <h1>__TITLE__</h1>
  <span class="ctrl">colour tips by
    <select id="colorby">
      <option value="fident">identity to seed</option>
      <option value="novelty">reference novelty</option>
      <option value="domain">domain novelty</option>
    </select></span>
  <span class="ctrl">highlight <input id="search" placeholder="acc / orf substring" size="18"></span>
  <span class="ctrl" id="tipcount"></span>
  <div id="legend"></div>
</div>
<div id="wrap"><svg id="svg" xmlns="http://www.w3.org/2000/svg"></svg></div>
<div id="tooltip"></div>
<script>
var DATA = __PAYLOAD__;

// --- minimal newick parser: returns nested {children:[], name, len} ---
function parseNewick(s) {
  var i = 0;
  function node() {
    var n = {children: [], name: "", len: 0};
    if (s[i] === "(") {
      i++;
      while (true) {
        n.children.push(node());
        if (s[i] === ",") { i++; continue; }
        if (s[i] === ")") { i++; break; }
        break;
      }
    }
    var start = i;
    while (i < s.length && "():;,".indexOf(s[i]) === -1) i++;
    var tok = s.slice(start, i);
    var ci = tok.lastIndexOf(":");
    if (ci >= 0) { n.name = tok.slice(0, ci); n.len = parseFloat(tok.slice(ci + 1)) || 0; }
    else {
      var c2 = tok.indexOf(":");
      n.name = tok; n.len = 0;
    }
    if (s[i] === ":") { i++; var st2 = i; while (i < s.length && "():;,".indexOf(s[i]) === -1) i++; n.len = parseFloat(s.slice(st2, i)) || 0; }
    return n;
  }
  var root = node();
  return root;
}

function layout(root) {
  // rectangular phylogram: x = cumulative length, y = leaf order
  var leaves = [], maxX = 0, ymin = 0;
  function walk(n, x) {
    n.x = x + (n.len || 0);
    if (!n.children.length) {
      n.y = leaves.length;
      leaves.push(n);
    } else {
      n.children.forEach(function(c) { walk(c, n.x); });
      n.y = (n.children[0].y + n.children[n.children.length - 1].y) / 2;
    }
    maxX = Math.max(maxX, n.x);
  }
  walk(root, 0);
  return {leaves: leaves, maxX: maxX || 1};
}

var NOV_COLORS = {
  "in-reference": "#2ca02c",
  "known-family-variant": "#8bc34a",
  "distant-reference-match": "#ff9800",
  "no-reference-hit": "#d62728"
};
function fidentColor(f) {
  if (f === null || f === undefined) return "#999";
  // 0.2 -> blue (distant), 0.95 -> red (close)
  var t = Math.max(0, Math.min(1, (f - 0.2) / 0.75));
  var r = Math.round(30 + t * 200), b = Math.round(200 - t * 170), g = Math.round(90 - t * 40);
  return "rgb(" + r + "," + Math.max(30, g) + "," + b + ")";
}

function render() {
  var root = parseNewick(DATA.newick);
  var lay = layout(root);
  var n = lay.leaves.length;
  var rowH = n > 1500 ? 6 : (n > 600 ? 9 : 13);
  var H = n * rowH + 40, W = 1500;
  var xpad = 30, labelX = xpad + 640;
  var xscale = 600 / lay.maxX;
  var svg = document.getElementById("svg");
  svg.setAttribute("width", W);
  svg.setAttribute("height", H);
  var colorby = document.getElementById("colorby").value;
  var hl = document.getElementById("search").value.trim().toLowerCase();
  var parts = [];
  function Y(y) { return (y * rowH + 20).toFixed(1); }
  function X(x) { return (xpad + x * xscale).toFixed(1); }
  function edges(nd) {
    nd.children.forEach(function(c) {
      parts.push('<line x1="' + X(nd.x) + '" y1="' + Y(nd.y) + '" x2="' + X(nd.x) + '" y2="' + Y(c.y) + '" stroke="#bbb" stroke-width="0.7"/>');
      parts.push('<line x1="' + X(nd.x) + '" y1="' + Y(c.y) + '" x2="' + X(c.x) + '" y2="' + Y(c.y) + '" stroke="#bbb" stroke-width="0.7"/>');
      edges(c);
    });
  }
  edges(root);
  lay.leaves.forEach(function(leaf) {
    var id = leaf.name;
    var tip = DATA.tips[id];
    var isSeed = DATA.seeds.indexOf(id) >= 0;
    var col, r = isSeed ? 4 : Math.max(2, rowH * 0.32);
    if (isSeed) col = "#000";
    else if (!tip) col = "#bbb";
    else if (colorby === "fident") col = fidentColor(tip.fident);
    else if (colorby === "novelty") col = NOV_COLORS[tip.novelty_class] || "#999";
    else col = (tip.novel_domains && tip.novel_domains.length) ? "#7b1fa2" : "#ccc";
    var dim = hl && id.toLowerCase().indexOf(hl) === -1 ? ' opacity="0.18"' : "";
    var flash = hl && id.toLowerCase().indexOf(hl) >= 0 ? ' stroke="#000" stroke-width="1.2"' : "";
    parts.push('<circle class="tip-dot" data-id="' + id + '" cx="' + X(leaf.x) + '" cy="' + Y(leaf.y) + '" r="' + r + '" fill="' + col + '"' + dim + flash + '/>');
    if (rowH >= 9) {
      parts.push('<text x="' + labelX + '" y="' + (parseFloat(Y(leaf.y)) + 3) + '" font-size="9" fill="#666"' + dim + '>' + id + "</text>");
    }
  });
  svg.innerHTML = parts.join("");
  document.getElementById("tipcount").textContent = n + " tips";
  var leg = document.getElementById("legend");
  if (colorby === "novelty") {
    leg.innerHTML = Object.keys(NOV_COLORS).map(function(k) {
      return '<span class="sw" style="background:' + NOV_COLORS[k] + '"></span>' + k;
    }).join("") + '<span class="sw" style="background:#000"></span>seed';
  } else if (colorby === "domain") {
    leg.innerHTML = '<span class="sw" style="background:#7b1fa2"></span>has domain(s) not in seed<span class="sw" style="background:#ccc"></span>seed-like architecture<span class="sw" style="background:#000"></span>seed';
  } else {
    leg.innerHTML = '<span class="sw" style="background:' + fidentColor(0.2) + '"></span>20% identity<span class="sw" style="background:' + fidentColor(0.575) + '"></span>~58%<span class="sw" style="background:' + fidentColor(0.95) + '"></span>95%<span class="sw" style="background:#000"></span>seed';
  }
  // tooltips
  var tt = document.getElementById("tooltip");
  svg.addEventListener("mousemove", function(ev) {
    var t = ev.target;
    if (t.classList && t.classList.contains("tip-dot")) {
      var id = t.getAttribute("data-id");
      var tip = DATA.tips[id];
      var txt = id + "\n";
      if (DATA.seeds.indexOf(id) >= 0) txt += "QUERY SEED\n";
      if (tip) {
        txt += "identity to seed: " + (tip.fident !== null ? (tip.fident * 100).toFixed(1) + "%" : "?") +
          "  alnlen: " + tip.alnlen + "  evalue: " + tip.evalue +
          "\nSRA: " + tip.sra +
          "\nreference: " + (tip.ref_acc ? tip.ref_acc + " (" + tip.ref_pident.toFixed(1) + "%)" : "no hit") +
          "\nnovelty: " + tip.novelty_class +
          "\ndomains: " + (tip.domains.length ? tip.domains.join(", ") : "none detected") +
          (tip.novel_domains.length ? "\nNOVEL domains: " + tip.novel_domains.join(", ") : "");
      } else txt += "no annotation (seed or unannotated tip)";
      tt.textContent = txt;
      tt.style.display = "block";
      tt.style.left = Math.min(ev.clientX + 14, window.innerWidth - 400) + "px";
      tt.style.top = (ev.clientY + 10) + "px";
    } else tt.style.display = "none";
  });
  svg.addEventListener("mouseleave", function() { tt.style.display = "none"; });
}
document.getElementById("colorby").addEventListener("change", render);
document.getElementById("search").addEventListener("input", render);
render();
</script>
</body>
</html>
"""

if __name__ == "__main__":
    sys.exit(main())
