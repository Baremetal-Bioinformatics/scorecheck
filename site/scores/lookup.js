"use strict";
// Catalog text comes from many sources, so it is only ever added as text, never as HTML.
const REPO = "https://github.com/Baremetal-Bioinformatics/scorecheck";
const CATALOG = "https://www.pgscatalog.org/";
const PAGE = 50;
const CHECKS = {
  file: ["File structure", "Original file compared with the harmonized GRCh37 file"],
  build: ["Genome build", "Positions compared with the build stated for the file"],
  direction: ["Direction", "Weights compared with a reference study of the same trait"],
};
const LABELS = {n: "No flag", r: "Needs review", a: "No answer", "-": "Not assessed"};

const $ = id => document.getElementById(id);
const fold = s => s.normalize("NFD").replace(/[̀-ͯ]/g, "").toLowerCase();
const num = n => n.toLocaleString("en-US");
const date = s => new Date(s + "T00:00:00Z").toLocaleDateString("en-GB",
  {day: "numeric", month: "long", year: "numeric", timeZone: "UTC"});

function el(tag, props = {}, ...children) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(props)) k in e ? (e[k] = v) : e.setAttribute(k, v);
  e.append(...children.filter(c => c !== "" && c != null));
  return e;
}
const link = (href, text) => el("a", {href}, text);
const mark = (code, text) => el("span", {className: "mark " + (code === "-" ? "x" : code)}, text);

let index, rows, loading;
const shards = {};
const title = document.title;

async function json(path) {
  const r = await fetch(path);
  if (!r.ok) throw new Error(path + " " + r.status);
  return r.json();
}

async function load() {
  index = await json("data/index.json");
  rows = Object.entries(index.scores).map(([id, [trait, mapped, pub, codes]]) => {
    const [author, paper, journal, year, doi, pmid] = index.publications[pub];
    return {
      id, trait, mapped, codes, author, paper, year,
      traits: fold(trait + " " + mapped),
      text: fold([id, trait, mapped, pub, author, paper, journal, year, doi, pmid].join(" ")),
    };
  });
  const tally = index.checks.map((c, k) => {
    const t = {n: 0, r: 0, a: 0, "-": 0};
    for (const row of rows) t[row.codes[k]]++;
    return [c, t];
  });
  index.totals = Object.fromEntries(tally.map(([c, t]) => [c, t.n + t.r + t.a]));
  $("totals").replaceChildren(...tally.map(([c, t]) => el("tr", {},
    el("th", {scope: "row"}, CHECKS[c][0]),
    ...[index.totals[c], t.n, t.r, t.a].map(n => el("td", {}, num(n))))));
}

// "pgs718" and "PGS000718" both mean the same score.
function scoreId(text) {
  const m = /^\s*pgs0*(\d{1,6})\s*$/i.exec(text);
  return m && "PGS" + m[1].padStart(6, "0");
}

function search(q, only) {
  const phrase = fold(q.trim()), words = phrase.split(/\s+/).filter(Boolean);
  const rank = r => r.traits.startsWith(phrase) ? 0 : r.traits.includes(phrase) ? 1
    : words.every(w => r.traits.includes(w)) ? 2 : 3;
  return rows
    .filter(r => (!only || r.codes !== "---") && words.every(w => r.text.includes(w)))
    .map(r => [rank(r), r])
    .sort(([a, x], [b, y]) => a - b || (x.id < y.id ? -1 : 1))
    .map(x => x[1]);
}

let shown = PAGE;
function list() {
  const params = new URLSearchParams(location.search);
  const q = params.get("q") || "", only = params.has("assessed");
  if (document.activeElement !== $("q")) $("q").value = q;
  $("only").checked = only;
  const active = q.trim() !== "" || only;
  $("cover").hidden = active;
  $("results").hidden = $("more").hidden = true;
  if (!active) return void ($("count").textContent = "");
  const found = search(q, only);
  $("count").textContent = found.length
    ? `${num(found.length)} ${found.length === 1 ? "score" : "scores"}`
    : only ? "No assessed scores match. Try including scores we haven't assessed."
      : "No scores match. Try fewer words, or a broader trait.";
  $("results").replaceChildren(...found.slice(0, shown).map(r => {
    const marks = [...r.codes].flatMap((c, k) => c === "-" ? []
      : [el("li", {}, mark(c, `${CHECKS[index.checks[k]][0]}: ${LABELS[c].toLowerCase()}`))]);
    return el("li", {},
      el("div", {},
        link("#" + r.id, r.trait),
        el("div", {className: "sub"}, el("b", {}, r.id), ` · ${r.author}, ${r.year} · ${r.paper}`)),
      el("ul", {}, ...(marks.length ? marks : [el("li", {}, mark("-", "Not assessed"))])));
  }));
  $("results").hidden = !found.length;
  $("more").hidden = found.length <= shown;
}

function citation(pub) {
  const [author, paper, journal, year, doi, pmid] = index.publications[pub];
  const url = doi ? "https://doi.org/" + encodeURI(doi)
    : pmid ? "https://pubmed.ncbi.nlm.nih.gov/" + encodeURIComponent(pmid) : "";
  return el("p", {className: "cite"}, url ? link(url, paper) : paper,
    ` ${author} and others, ${journal}, ${year}.`.replace("  ", " "));
}

function checkBlock(name, r) {
  const [heading, what] = CHECKS[name];
  if (!r) {
    const n = num(index.totals[name]);
    const why = {
      file: `This score wasn't one of the ${n} we've compared so far.`,
      build: `We've run this check on ${n} scores so far, and this isn't one of them.`,
      direction: `We've run this check on ${n} scores so far, nearly all for blood lipids.`,
    }[name];
    return el("div", {className: "check empty"},
      el("h3", {}, heading, mark("-", LABELS["-"])), el("p", {}, why));
  }
  const code = Object.entries(index.codes).find(([, v]) => v === r.status)[0];
  return el("div", {className: "check"},
    el("h3", {}, heading, mark(code, LABELS[code])),
    el("p", {}, r.summary),
    r.note ? el("p", {}, r.note) : "",
    r.why ? el("p", {className: "why"}, el("b", {}, "Possible reasons. "), r.why) : "",
    el("p", {className: "src"}, what + ". ",
      link(`${REPO}/blob/main/${r.table}`, "Data"), " · ",
      link(`${REPO}/blob/main/${r.log}`, "Research log"),
      r.sha256 ? el("details", {}, el("summary", {}, "File versions we checked"),
        ...Object.entries(r.sha256).map(([k, v]) =>
          el("div", {}, `${k === "original" ? "Original" : "Harmonized " + k}, SHA-256 `, el("code", {}, v)))) : ""));
}

function about(id, m) {
  const mix = (list, empty) => list?.length ? list.map(([a, p]) => `${a} ${p}%`).join(", ") : empty;
  const stated = {NR: "Not reported"};
  const items = [
    ["Name", m.name],
    ["Mapped trait", m.mapped.join("; ")],
    ["How it was made", [m.method, m.details].filter(Boolean).join(". ")],
    ["Variants", num(m.variants) + (m.interactions ? `, plus ${num(m.interactions)} interaction terms` : "")],
    ["Stated genome build", stated[m.build] || m.build],
    ["Weight type", stated[m.weights] || m.weights],
    ["Ancestry of source studies", mix(m.ancestry.gwas, "Not listed")],
    ["Ancestry in development", mix(m.ancestry.development, "Not listed")],
    ["Ancestry in evaluation", mix(m.ancestry.evaluation, "Not listed")],
    ["In the Catalog since", date(m.released)],
    ["License", m.license || link("https://www.ebi.ac.uk/about/terms-of-use", "EMBL-EBI terms of use")],
  ];
  return el("section", {style: "border:0;padding:0"}, el("h2", {}, "About this score"),
    el("dl", {className: "about"}, ...items.map(([k, v]) => el("div", {}, el("dt", {}, k), el("dd", {}, v)))),
    el("p", {className: "hint"}, `From the PGS Catalog release of ${date(index.catalog_release)}. `,
      link(`${CATALOG}score/${id}/`, "See the current Catalog page")));
}

function commands(id) {
  const base = `https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/${id}/ScoringFiles/Harmonized/${id}_hmPOS_GRCh$build.txt.gz`;
  return `git clone ${REPO}.git
cd scorecheck
mkdir -p cache
for build in 37 38; do
  curl -f -o cache/${id}.$build.gz \\
    ${base}
done
python3 buildcheck.py cache/${id}.37.gz cache/${id}.38.gz`;
}

const crumb = () => {
  const a = link(location.pathname + location.search, "← Back to search");
  a.onclick = e => {
    if (e.metaKey || e.ctrlKey || e.shiftKey) return;
    e.preventDefault();
    history.pushState(null, "", a.href);
    render(true);
  };
  return el("p", {className: "crumb"}, a);
};

async function score(id) {
  const box = $("score");
  if (!index.scores[id]) {
    box.replaceChildren(crumb(), el("h1", {tabIndex: -1}, `${id} isn't in this release`),
      el("p", {className: "lead"}, `We use the PGS Catalog release of ${date(index.catalog_release)}. A newer score won't be here yet. `,
        link(`${CATALOG}score/${id}/`, "Look for it in the Catalog")));
    return;
  }
  const shard = id.slice(0, 6);
  shards[shard] ||= json(`data/${shard}.json`).catch(e => { delete shards[shard]; throw e; });
  const m = (await shards[shard])[id];
  if (location.hash.toUpperCase() !== "#" + id) return;
  const any = Object.keys(m.checks).length;
  const issue = `${REPO}/issues/new?title=${encodeURIComponent("Comment on " + id)}`;
  box.replaceChildren(crumb(),
    el("h1", {tabIndex: -1}, m.trait),
    el("p", {className: "cite"}, el("b", {}, id)),
    citation(m.publication),
    el("div", {className: "cols"},
      el("section", {style: "border:0;padding:0"}, el("h2", {}, "What we checked"),
        ...index.checks.map(c => checkBlock(c, m.checks[c])),
        el("p", {className: "hint"}, any ? `Checked ${date(index.checked)}. The file may have changed since. ` : "",
          "These checks look at the file, not at how well the score predicts anything. “No flag” doesn't mean a score is correct. ",
          link("../index.html#method", "How the checks work"))),
      about(id, m)),
    el("div", {className: "after"}, el("h2", {}, "Check it yourself"),
      el("p", {style: "margin-top:12px"}, "This downloads the score's two harmonized files and runs the genome build check. You need Python 3.11 or newer. The check gives no answer for files without variant IDs."),
      el("pre", {tabIndex: 0, "aria-label": "Commands"}, el("code", {}, commands(id))),
      el("p", {}, "The ", link(`${REPO}/blob/main/USAGE.md`, "usage guide"), " covers the direction check, which needs a reference study you choose.")),
    el("div", {className: "after"}, el("h2", {}, "Know this score?"),
      el("p", {style: "margin:12px 0 20px"}, "Tell us if something here looks wrong, or if we've missed a reason for a result. We especially welcome comments from the people who made the score."),
      el("div", {className: "actions"}, el("a", {className: "button", href: issue}, "Comment on GitHub"),
        link(`${REPO}/blob/main/CONTRIBUTING.md#comment-on-a-result`, "What to include"))));
}

let last;
async function render(moved) {
  // Following a link can fire both hashchange and popstate.
  if (moved && location.href === last) return;
  last = location.href;
  try {
    await (loading ||= load().catch(e => { loading = null; throw e; }));
    const m = /^#(PGS\d{6})$/i.exec(location.hash), id = m && m[1].toUpperCase();
    if (id) await score(id); else list();
    $("find").hidden = !!id;
    $("score").hidden = !id;
    document.title = id ? `${id} · Scorecheck` : title;
    if (moved && id) { scrollTo(0, 0); $("score").querySelector("h1").focus({preventScroll: true}); }
  } catch (e) {
    console.error(e);
    $("find").hidden = false;
    $("score").hidden = true;
    $("count").textContent = "The score data didn't load. Check your connection and reload the page.";
  }
}

function go(push) {
  const q = $("q").value.trim(), p = new URLSearchParams();
  if (q) p.set("q", q);
  if ($("only").checked) p.set("assessed", "1");
  const url = location.pathname + (p.size ? "?" + p : "");
  shown = PAGE;
  if (url !== location.pathname + location.search) history[push ? "pushState" : "replaceState"](null, "", url);
  render();
}

let timer;
$("q").addEventListener("input", () => { clearTimeout(timer); timer = setTimeout(go, 150); });
$("only").addEventListener("change", () => go(true));
$("form").addEventListener("submit", e => {
  e.preventDefault();
  clearTimeout(timer);
  const id = scoreId($("q").value);
  if (id) location.hash = id; else go(true);
});
$("more").addEventListener("click", () => {
  const first = shown;
  shown += PAGE;
  list();
  $("results").children[first]?.querySelector("a").focus();
});
addEventListener("hashchange", () => render(true));
addEventListener("popstate", () => render(true));

// The front page sends every search here. An ID goes straight to its score.
const direct = !location.hash && scoreId(new URLSearchParams(location.search).get("q") || "");
if (direct) history.replaceState(null, "", location.pathname + "#" + direct);
render();
