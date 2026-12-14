suppressPackageStartupMessages({
  library(readr)
  library(jsonlite)
})

cat("Building self-contained interactive Clinical Decision Tool HTML...\n")

dash_json <- readLines("results/clinical_tool/dashboard_embedded_data.json", warn = FALSE)
dash_json_str <- paste(dash_json, collapse = "\n")

patients_df <- read_csv("results/clinical_tool/validated_patient_decision_reports.csv", show_col_types = FALSE)
patients_json_str <- toJSON(patients_df, dataframe = "rows", auto_unbox = TRUE, na = "null")

html_template <- '<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Dual-Compartment Anti-CD38 Clinical Decision & Scoring Tool | Multiple Myeloma</title>
<style>
  :root {
    --bg: #f4f7fa;
    --card: #ffffff;
    --navy: #14284b;
    --navy-light: #24406e;
    --teal: #0f8b6d;
    --teal-bg: #e7f6f1;
    --amber: #c97a10;
    --amber-bg: #fef5e7;
    --crimson: #b92c2c;
    --crimson-bg: #fdecec;
    --blue: #2063a8;
    --blue-bg: #ebf3fb;
    --purple: #6f3fa0;
    --purple-bg: #f4eefb;
    --border: #dce3ec;
    --text: #1c2838;
    --muted: #5a6a7e;
    --shadow: 0 2px 10px rgba(20, 40, 75, 0.06);
  }
  * { box-sizing: border-box; margin: 0; padding: 0; }
  body {
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
    background: var(--bg);
    color: var(--text);
    line-height: 1.5;
  }
  header {
    background: linear-gradient(135deg, #0f1f3d 0%, #1c3a6b 65%, #165e6b 100%);
    color: #fff;
    padding: 20px 28px 16px;
    border-bottom: 3px solid #16a085;
  }
  .header-top { display: flex; justify-content: space-between; align-items: flex-start; flex-wrap: wrap; gap: 12px; }
  header h1 { font-size: 1.38rem; font-weight: 700; letter-spacing: -0.01em; }
  header p { font-size: 0.87rem; color: #cfe0f5; margin-top: 4px; max-width: 960px; }
  .badge-pill {
    display: inline-block; padding: 4px 10px; border-radius: 999px; font-size: 0.74rem; font-weight: 600;
    background: rgba(255,255,255,0.14); color: #e8f4ff; border: 1px solid rgba(255,255,255,0.22);
  }
  .tabs {
    display: flex; gap: 6px; background: #fff; padding: 10px 28px 0; border-bottom: 1px solid var(--border);
    flex-wrap: wrap;
  }
  .tab-btn {
    padding: 10px 18px; border: none; background: transparent; cursor: pointer; font-size: 0.9rem; font-weight: 600;
    color: var(--muted); border-bottom: 3px solid transparent; transition: all 0.15s;
  }
  .tab-btn:hover { color: var(--navy); }
  .tab-btn.active { color: var(--navy); border-bottom-color: var(--teal); }
  main { max-width: 1460px; margin: 20px auto 40px; padding: 0 22px; }
  .tab-panel { display: none; }
  .tab-panel.active { display: block; }
  .grid-2 { display: grid; grid-template-columns: 1.08fr 0.92fr; gap: 20px; align-items: start; }
  @media (max-width: 1050px) { .grid-2 { grid-template-columns: 1fr; } }
  .card {
    background: var(--card); border: 1px solid var(--border); border-radius: 10px; padding: 18px 20px;
    box-shadow: var(--shadow); margin-bottom: 16px;
  }
  .card h2 { font-size: 1.04rem; color: var(--navy); margin-bottom: 10px; display: flex; align-items: center; gap: 8px; }
  .card h3 { font-size: 0.9rem; color: var(--navy-light); margin: 12px 0 8px; text-transform: uppercase; letter-spacing: 0.04em; }
  .preset-bar { display: flex; flex-wrap: wrap; gap: 7px; margin-bottom: 12px; }
  .preset-btn {
    padding: 6px 11px; border-radius: 6px; border: 1px solid #c6d4e5; background: #f8fafd; color: var(--navy);
    font-size: 0.78rem; font-weight: 600; cursor: pointer; transition: all 0.15s;
  }
  .preset-btn:hover { background: var(--blue-bg); border-color: var(--blue); }
  .preset-btn.active-preset { background: var(--navy); color: #fff; border-color: var(--navy); }
  .control-grid { display: grid; grid-template-columns: 1fr 1fr; gap: 10px 18px; }
  @media (max-width: 650px) { .control-grid { grid-template-columns: 1fr; } }
  .slider-row { margin-bottom: 6px; }
  .slider-head { display: flex; justify-content: space-between; font-size: 0.81rem; margin-bottom: 2px; }
  .slider-head label { font-weight: 600; color: var(--text); }
  .slider-val { font-family: ui-monospace, Consolas, monospace; font-weight: 700; color: var(--blue); }
  input[type="range"] { width: 100%; accent-color: var(--navy); cursor: pointer; }
  .check-grid { display: flex; flex-wrap: wrap; gap: 8px; margin-top: 6px; }
  .check-chip {
    display: inline-flex; align-items: center; gap: 6px; padding: 5px 10px; border-radius: 6px;
    border: 1px solid var(--border); background: #fafbfd; font-size: 0.8rem; font-weight: 600; cursor: pointer;
  }
  .check-chip input { accent-color: var(--crimson); }
  .track-selector { display: flex; gap: 8px; flex-wrap: wrap; margin-bottom: 12px; }
  .track-opt {
    flex: 1; min-width: 145px; padding: 9px 11px; border-radius: 8px; border: 2px solid var(--border);
    background: #fff; cursor: pointer; text-align: left; transition: all 0.15s;
  }
  .track-opt strong { display: block; font-size: 0.82rem; color: var(--navy); }
  .track-opt span { font-size: 0.73rem; color: var(--muted); }
  .track-opt.selected { border-color: var(--teal); background: var(--teal-bg); }
  .guardrail-box {
    padding: 10px 12px; border-radius: 8px; font-size: 0.8rem; margin: 10px 0;
    border-left: 4px solid var(--blue); background: var(--blue-bg); color: #173a61;
  }
  .guardrail-box.warn { border-left-color: var(--amber); background: var(--amber-bg); color: #6e4206; }
  .score-hero {
    display: flex; align-items: center; justify-content: space-between; gap: 16px; padding: 16px;
    border-radius: 10px; border: 1px solid var(--border); margin-bottom: 14px; flex-wrap: wrap;
  }
  .score-hero.tier1 { background: var(--teal-bg); border-color: #9edbc9; }
  .score-hero.tier2 { background: var(--amber-bg); border-color: #f3cf93; }
  .score-hero.tier3 { background: var(--crimson-bg); border-color: #f2b4b4; }
  .score-num { font-size: 2.4rem; font-weight: 800; line-height: 1; }
  .tier1 .score-num { color: var(--teal); }
  .tier2 .score-num { color: var(--amber); }
  .tier3 .score-num { color: var(--crimson); }
  .tier-title { font-size: 1.05rem; font-weight: 700; color: var(--navy); }
  .tier-sub { font-size: 0.8rem; color: var(--muted); margin-top: 2px; }
  .endotype-list { display: flex; flex-wrap: wrap; gap: 7px; margin: 8px 0 12px; }
  .endo-chip {
    padding: 5px 10px; border-radius: 6px; font-size: 0.78rem; font-weight: 700;
    background: var(--crimson-bg); color: var(--crimson); border: 1px solid #f0b9b9;
  }
  .endo-chip.ok { background: var(--teal-bg); color: var(--teal); border-color: #a8decb; }
  .endo-chip.purple { background: var(--purple-bg); color: var(--purple); border-color: #d3bced; }
  .rescue-item {
    padding: 10px 12px; border-radius: 8px; border: 1px solid var(--border); background: #fbfcfe;
    margin-bottom: 8px; font-size: 0.83rem;
  }
  .rescue-item strong { color: var(--navy); display: block; margin-bottom: 2px; }
  .rescue-ev { font-size: 0.75rem; color: var(--teal); font-weight: 600; }
  .btn-row { display: flex; gap: 8px; flex-wrap: wrap; margin-top: 12px; }
  .btn {
    padding: 8px 14px; border-radius: 7px; border: none; font-size: 0.82rem; font-weight: 600; cursor: pointer;
    background: var(--navy); color: #fff;
  }
  .btn.secondary { background: #e9eef5; color: var(--navy); }
  .btn:hover { opacity: 0.92; }
  .kpi-grid { display: grid; grid-template-columns: repeat(4, 1fr); gap: 12px; margin-bottom: 16px; }
  @media (max-width: 900px) { .kpi-grid { grid-template-columns: repeat(2, 1fr); } }
  .kpi {
    background: #fff; border: 1px solid var(--border); border-radius: 9px; padding: 14px 16px; box-shadow: var(--shadow);
  }
  .kpi .k-val { font-size: 1.45rem; font-weight: 800; color: var(--navy); }
  .kpi .k-lbl { font-size: 0.77rem; color: var(--muted); margin-top: 2px; }
  table { width: 100%; border-collapse: collapse; font-size: 0.8rem; }
  th, td { padding: 8px 10px; border-bottom: 1px solid var(--border); text-align: left; vertical-align: top; }
  th { background: #f2f5f9; color: var(--navy); font-weight: 700; position: sticky; top: 0; }
  .table-wrap { max-height: 440px; overflow: auto; border: 1px solid var(--border); border-radius: 8px; }
  .bar-track { height: 10px; background: #e6ecf4; border-radius: 999px; overflow: hidden; margin-top: 4px; }
  .bar-fill { height: 100%; border-radius: 999px; background: linear-gradient(90deg, #1b9e77, #2063a8); }
  .filter-bar { display: flex; gap: 10px; margin-bottom: 10px; flex-wrap: wrap; align-items: center; }
  .filter-bar select, .filter-bar input {
    padding: 7px 10px; border: 1px solid var(--border); border-radius: 6px; font-size: 0.82rem; background: #fff;
  }
  .dropzone {
    border: 2px dashed #9cb3cf; border-radius: 10px; padding: 26px; text-align: center; background: #f8fbff;
    cursor: pointer; transition: all 0.15s;
  }
  .dropzone:hover { border-color: var(--teal); background: var(--teal-bg); }
  footer {
    text-align: center; font-size: 0.77rem; color: var(--muted); padding: 16px 20px 30px;
    border-top: 1px solid var(--border); margin-top: 24px;
  }
</style>
</head>
<body>

<header>
  <div class="header-top">
    <div>
      <h1>Dual-Compartment Anti-CD38 Efficacy Predictor &amp; Clinical Decision Support Tool</h1>
      <p>Multi-omics precision stratification for Daratumumab &amp; Isatuximab in Multiple Myeloma — Validated across 8 clinical cohorts (2,394 bulk/microarray biopsies, 151,639 single BM cells, 2,471 MD5-verified <em>ex vivo</em> EMMA curves).</p>
    </div>
    <div>
      <span class="badge-pill">v1.0 Research Prototype</span>
      <span class="badge-pill">Zero-Leakage Frozen Reference</span>
      <span class="badge-pill">Simpson&#39;s Paradox Firewall</span>
    </div>
  </div>
</header>

<nav class="tabs">
  <button class="tab-btn active" onclick="switchTab(\'scorer\', this)">1. Individual Patient Scorer &amp; Rescue</button>
  <button class="tab-btn" onclick="switchTab(\'flowchart\', this)">2. Dual-Compartment Clinical Flowchart</button>
  <button class="tab-btn" onclick="switchTab(\'validation\', this)">3. 8-Cohort Validation &amp; 139 Real Patients</button>
  <button class="tab-btn" onclick="switchTab(\'batch\', this)">4. Batch CSV Scorer (Local / Private)</button>
</nav>

<main>
  <!-- ==================== TAB 1: INTERACTIVE SCORER ==================== -->
  <section id="tab-scorer" class="tab-panel active">
    <div class="card">
      <h2>Quick-Load Real Clinical Archetypes (Click to Simulate)</h2>
      <div class="preset-bar">
        <button class="preset-btn active-preset" onclick="loadPreset(\'ifm_cr\', this)">IFM2017-03 CR Responder (Dual CITE)</button>
        <button class="preset-btn" onclick="loadPreset(\'ifm_cd16_nr\', this)">IFM A026004: NK CD16-Shedding NR</button>
        <button class="preset-btn" onclick="loadPreset(\'kydar_ezh2_nr\', this)">KYDAR NR: 1q21+/FOXM1 + EZH2/KDM6A</button>
        <button class="preset-btn" onclick="loadPreset(\'moffitt_t414\', this)">Moffitt t(4;14) CDC + CD47 Escape</button>
        <button class="preset-btn" onclick="loadPreset(\'rotterdam_t1114\', this)">t(11;14) BCL2-High + BM NK ADCC Collapse</button>
        <button class="preset-btn" onclick="loadPreset(\'wholebm_nr\', this)">Unsorted Whole-BM Myeloid-Inflamed NR</button>
      </div>
    </div>

    <div class="grid-2">
      <!-- LEFT: INPUT CONTROLS -->
      <div>
        <div class="card">
          <h2>Step 1: Specimen Compartment Router (Defeats Simpson&#39;s Paradox)</h2>
          <div class="track-selector">
            <button class="track-opt selected" id="opt-TRACK_C_DUAL_CITE_FLOW" onclick="setTrack(\'TRACK_C_DUAL_CITE_FLOW\')">
              <strong>Track C: Dual Tumor + NK Flow/CITE</strong>
              <span>Gold Standard (IFM AUROC 0.958)</span>
            </button>
            <button class="track-opt" id="opt-TRACK_A_CD138_ENRICHED" onclick="setTrack(\'TRACK_A_CD138_ENRICHED\')">
              <strong>Track A: CD138+ Enriched MMPC</strong>
              <span>KYDAR Ext AUROC 0.884; Moffitt n=708</span>
            </button>
            <button class="track-opt" id="opt-TRACK_B_WHOLE_BM" onclick="setTrack(\'TRACK_B_WHOLE_BM\')">
              <strong>Track B: Unsorted Whole-BM Bulk</strong>
              <span>IFM Nested CV 0.708 / ZS 0.785</span>
            </button>
          </div>

          <div class="slider-row">
            <div class="slider-head">
              <label>Lineage Purity Audit: &Delta;Purity = mean(SDC1,CD38,IRF4,XBP1) &minus; mean(S100A8,FCGR3A)</label>
              <span class="slider-val" id="val-purity">+2.95 (CD138+ Ref)</span>
            </div>
            <input type="range" id="in-purity" min="-4.5" max="5.0" step="0.05" value="2.95" oninput="onPurityMove()">
          </div>
          <div id="guardrail-banner" class="guardrail-box"></div>
        </div>

        <div class="card" id="box-tumor">
          <h2>Step 2A: Tumor-Intrinsic Modules &amp; Genomics (Standardized Z-Score)</h2>
          <div class="control-grid">
            <div class="slider-row">
              <div class="slider-head"><label>CD38 Pos Regulators (XBP1/IRF4/KDM6A)</label><span class="slider-val" id="val-pos">+0.8</span></div>
              <input type="range" id="in-pos" min="-2.5" max="2.5" step="0.1" value="0.8" oninput="recalc()">
            </div>
            <div class="slider-row">
              <div class="slider-head"><label>EZH2/PRC2 CD38 Repressors (NegReg)</label><span class="slider-val" id="val-neg">-0.5</span></div>
              <input type="range" id="in-neg" min="-2.5" max="2.5" step="0.1" value="-0.5" oninput="recalc()">
            </div>
            <div class="slider-row">
              <div class="slider-head"><label>Isatuximab 1q+/FOXM1 Direct-Death Axis</label><span class="slider-val" id="val-1q">-0.6</span></div>
              <input type="range" id="in-1q" min="-2.5" max="2.5" step="0.1" value="-0.6" oninput="recalc()">
            </div>
            <div class="slider-row">
              <div class="slider-head"><label>Proliferation / MYC High-Risk Axis</label><span class="slider-val" id="val-prolif">-0.5</span></div>
              <input type="range" id="in-prolif" min="-2.5" max="2.5" step="0.1" value="-0.5" oninput="recalc()">
            </div>
            <div class="slider-row">
              <div class="slider-head"><label>OXPHOS / Mitochondrial Hypoxia</label><span class="slider-val" id="val-oxphos">-0.4</span></div>
              <input type="range" id="in-oxphos" min="-2.5" max="2.5" step="0.1" value="-0.4" oninput="recalc()">
            </div>
            <div class="slider-row">
              <div class="slider-head"><label>Tumor-Intrinsic NF-&kappa;B Resistance</label><span class="slider-val" id="val-nfkb">-0.5</span></div>
              <input type="range" id="in-nfkb" min="-2.5" max="2.5" step="0.1" value="-0.5" oninput="recalc()">
            </div>
            <div class="slider-row">
              <div class="slider-head"><label>CDC Complement Inhib (CD46/55/59)</label><span class="slider-val" id="val-cdc">-0.2</span></div>
              <input type="range" id="in-cdc" min="-2.5" max="2.5" step="0.1" value="-0.2" oninput="recalc()">
            </div>
            <div class="slider-row">
              <div class="slider-head"><label>UPR / PPIA KYDAR Folding Axis</label><span class="slider-val" id="val-upr">-0.3</span></div>
              <input type="range" id="in-upr" min="-2.5" max="2.5" step="0.1" value="-0.3" oninput="recalc()">
            </div>
            <div class="slider-row">
              <div class="slider-head"><label>Tumor CD47 (ADCP &ldquo;Don&#39;t-Eat-Me&rdquo;)</label><span class="slider-val" id="val-cd47">-0.3</span></div>
              <input type="range" id="in-cd47" min="-2.5" max="2.5" step="0.1" value="-0.3" oninput="recalc()">
            </div>
            <div class="slider-row">
              <div class="slider-head"><label>Tumor BCL2 (Anti-Apoptotic)</label><span class="slider-val" id="val-bcl2">-0.2</span></div>
              <input type="range" id="in-bcl2" min="-2.5" max="2.5" step="0.1" value="-0.2" oninput="recalc()">
            </div>
          </div>

          <h3>FISH Cytogenetics &amp; Somatic WES Drivers</h3>
          <div class="check-grid">
            <label class="check-chip"><input type="checkbox" id="chk-1q21" onchange="recalc()"> FISH amp/dup(1q21)</label>
            <label class="check-chip"><input type="checkbox" id="chk-t414" onchange="recalc()"> FISH t(4;14)</label>
            <label class="check-chip"><input type="checkbox" id="chk-t1114" onchange="recalc()"> FISH t(11;14)</label>
            <label class="check-chip"><input type="checkbox" id="chk-del17p" onchange="recalc()"> del(17p) / TP53 mut</label>
            <label class="check-chip"><input type="checkbox" id="chk-kdm6a" onchange="recalc()"> WES KDM6A mut</label>
          </div>
        </div>

        <div class="card" id="box-bme">
          <h2>Step 2B: Bone Marrow Microenvironment &amp; NK Surface CD16 Competence</h2>
          <div class="control-grid">
            <div class="slider-row">
              <div class="slider-head"><label>BM NK Surface CD16hi % (Flow / CITE ADT)</label><span class="slider-val" id="val-nk16">62%</span></div>
              <input type="range" id="in-nk16" min="5" max="90" step="1" value="62" oninput="recalc()">
            </div>
            <div class="slider-row">
              <div class="slider-head"><label>BM NK ADCC Transcriptome Z (Rotterdam)</label><span class="slider-val" id="val-nkz">+0.6</span></div>
              <input type="range" id="in-nkz" min="-2.5" max="2.5" step="0.1" value="0.6" oninput="recalc()">
            </div>
            <div class="slider-row">
              <div class="slider-head"><label>Whole-BM Lymphoid NFKB2/RELB Z</label><span class="slider-val" id="val-bmnfkb">+0.5</span></div>
              <input type="range" id="in-bmnfkb" min="-2.5" max="2.5" step="0.1" value="0.5" oninput="recalc()">
            </div>
            <div class="slider-row">
              <div class="slider-head"><label>Whole-BM Myeloid / cMo Inflammation Z</label><span class="slider-val" id="val-mye">-0.4</span></div>
              <input type="range" id="in-mye" min="-2.5" max="2.5" step="0.1" value="-0.4" oninput="recalc()">
            </div>
          </div>
        </div>
      </div>

      <!-- RIGHT: LIVE CLINICAL REPORT -->
      <div>
        <div class="card">
          <h2>Step 3: Individualized Anti-CD38 Stratification Report</h2>
          <div id="hero-card" class="score-hero tier1">
            <div>
              <div class="tier-title" id="out-tier">Tier 1: High Predicted Anti-CD38 Sensitivity</div>
              <div class="tier-sub" id="out-sub">Routed: Track C (Dual Tumor + NK Flow/CITE) | Composite Z = +0.71</div>
            </div>
            <div style="text-align:right;">
              <div class="score-num" id="out-score">76.1</div>
              <div style="font-size:0.72rem; color:var(--muted); font-weight:600;">Sensitivity Score (0&ndash;100)</div>
            </div>
          </div>

          <!-- Dual-Compartment SVG Quadrant Plot -->
          <div style="margin-bottom:14px;">
            <svg id="quad-svg" viewBox="0 0 460 225" style="width:100%; height:auto; border:1px solid var(--border); border-radius:8px; background:#fbfdff;">
              <!-- Quadrant fills -->
              <rect x="52" y="16" width="188" height="84" fill="#fef5e7" opacity="0.65"/>
              <rect x="240" y="16" width="198" height="84" fill="#e7f6f1" opacity="0.8"/>
              <rect x="52" y="100" width="188" height="84" fill="#fdecec" opacity="0.8"/>
              <rect x="240" y="100" width="198" height="84" fill="#fef5e7" opacity="0.65"/>
              <!-- Axes -->
              <line x1="240" y1="16" x2="240" y2="184" stroke="#8aa0b8" stroke-dasharray="4 3" stroke-width="1.2"/>
              <line x1="52" y1="100" x2="438" y2="100" stroke="#8aa0b8" stroke-dasharray="4 3" stroke-width="1.2"/>
              <rect x="52" y="16" width="386" height="168" fill="none" stroke="#b9c8da" stroke-width="1"/>
              <!-- Quadrant labels -->
              <text x="60" y="31" font-size="9.5" fill="#9a5c09" font-weight="700">Tumor Escape / Intact BME</text>
              <text x="248" y="31" font-size="9.5" fill="#0f8b6d" font-weight="700">Dual Sensitive (Optimal Anti-CD38)</text>
              <text x="60" y="176" font-size="9.5" fill="#b92c2c" font-weight="700">Dual Refractory (High Risk)</text>
              <text x="248" y="176" font-size="9.5" fill="#9a5c09" font-weight="700">Effector Collapse (NK CD16 Shedding)</text>
              <!-- Axis titles -->
              <text x="245" y="212" text-anchor="middle" font-size="10.5" fill="#14284b" font-weight="700">Tumor-Intrinsic Sensitivity Z-Score (Track A)</text>
              <text x="16" y="102" text-anchor="middle" font-size="10.5" fill="#14284b" font-weight="700" transform="rotate(-90 16 102)">BME / NK ADCC Z (Track B/C)</text>
              <!-- Reference patient dots -->
              <circle cx="315" cy="54" r="4" fill="#1b9e77" opacity="0.45"/>
              <circle cx="330" cy="40" r="4" fill="#1b9e77" opacity="0.45"/>
              <circle cx="290" cy="130" r="4" fill="#b92c2c" opacity="0.45"/>
              <circle cx="145" cy="142" r="4" fill="#b92c2c" opacity="0.45"/>
              <circle cx="120" cy="155" r="4" fill="#b92c2c" opacity="0.45"/>
              <!-- Current patient marker -->
              <circle id="pt-halo" cx="310" cy="60" r="13" fill="#14284b" opacity="0.15"/>
              <circle id="pt-dot" cx="310" cy="60" r="6.5" fill="#14284b" stroke="#ffffff" stroke-width="2"/>
              <text id="pt-lbl" x="322" y="64" font-size="10" font-weight="800" fill="#14284b">Current Patient</text>
            </svg>
          </div>

          <h3>Triggered Mechanistic Resistance Endotypes</h3>
          <div id="out-endotypes" class="endotype-list"></div>

          <h3>Actionable Biomarker-Guided Therapeutic Rescue Plan</h3>
          <div id="out-rescues"></div>

          <div class="btn-row">
            <button class="btn" onclick="downloadCurrentReport()">Download Clinical Report (.JSON)</button>
            <button class="btn secondary" onclick="window.print()">Print / Save PDF</button>
          </div>
        </div>
      </div>
    </div>
  </section>

  <!-- ==================== TAB 2: CLINICAL DECISION FLOWCHART ==================== -->
  <section id="tab-flowchart" class="tab-panel">
    <div class="card">
      <h2>End-to-End Dual-Compartment Clinical Routing &amp; Precision Rescue Architecture</h2>
      <p style="font-size:0.84rem; color:var(--muted); margin-bottom:14px;">
        Mandatory lineage-purity routing eliminates Compartment-Shift Simpson&#39;s Paradox (where whole-BM <code>NFKB2/RELB</code> weights invert from AUROC 0.80 to 0.104 on purified CD138+ plasma cells) while coupling tumor escape endotypes to post-transcriptional bone marrow NK CD16 competence.
      </p>
      <svg viewBox="0 0 1160 640" style="width:100%; height:auto; background:#fcfdff; border:1px solid var(--border); border-radius:10px;">
        <defs>
          <marker id="arr" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
            <path d="M 0 1 L 10 5 L 0 9 z" fill="#466285"/>
          </marker>
        </defs>

        <!-- Stage 0: Input -->
        <rect x="350" y="16" width="460" height="58" rx="10" fill="#14284b"/>
        <text x="580" y="40" text-anchor="middle" fill="#fff" font-size="14" font-weight="700">Incoming Myeloma Bone Marrow Multi-Omics Sample</text>
        <text x="580" y="60" text-anchor="middle" fill="#bdd6f5" font-size="11.5">RNA-seq / scRNA-seq / CITE-seq / Flow Cytometry + Clinical FISH &amp; WES</text>

        <!-- Arrow to Purity Router -->
        <line x1="580" y1="74" x2="580" y2="106" stroke="#466285" stroke-width="2" marker-end="url(#arr)"/>

        <!-- Stage 1: Purity Firewall -->
        <rect x="260" y="108" width="640" height="66" rx="10" fill="#ebf3fb" stroke="#2063a8" stroke-width="2"/>
        <text x="580" y="131" text-anchor="middle" fill="#14284b" font-size="13.5" font-weight="800">AUTOMATED COMPARTMENT PURITY ROUTER (Simpson&#39;s Paradox Firewall)</text>
        <text x="580" y="150" text-anchor="middle" fill="#2c4a70" font-size="11.5">&Delta;Purity = mean(SDC1, CD38, IRF4, XBP1) &minus; mean(S100A8, FCGR3A)  |  CD138+ Ref: +2.95  vs  Whole-BM Ref: &minus;2.87</text>
        <text x="580" y="166" text-anchor="middle" fill="#b92c2c" font-size="10.5" font-weight="700">HARD RULE: Never transfer unsorted Whole-BM NFKB2/RELB linear weights onto CD138+ MMPCs</text>

        <!-- Three Branch Arrows -->
        <line x1="360" y1="174" x2="185" y2="218" stroke="#466285" stroke-width="2" marker-end="url(#arr)"/>
        <line x1="580" y1="174" x2="580" y2="218" stroke="#466285" stroke-width="2" marker-end="url(#arr)"/>
        <line x1="800" y1="174" x2="975" y2="218" stroke="#466285" stroke-width="2" marker-end="url(#arr)"/>

        <!-- Track A -->
        <rect x="24" y="220" width="325" height="122" rx="10" fill="#fff" stroke="#2063a8" stroke-width="2"/>
        <rect x="24" y="220" width="325" height="28" rx="8" fill="#2063a8"/>
        <text x="186" y="239" text-anchor="middle" fill="#fff" font-size="12" font-weight="700">TRACK A: CD138+ Enriched MMPC (&Delta; &ge; +0.5)</text>
        <text x="38" y="268" fill="#1c2838" font-size="11" font-weight="700">&bull; Zero-Shot Unified Tumor Score (6 modules)</text>
        <text x="38" y="286" fill="#5a6a7e" font-size="10.5">  +CD38_PosReg &minus;EZH2/PRC2 &minus;1q+/FOXM1 &minus;Prolif &minus;OXPHOS &minus;NF&kappa;B</text>
        <text x="38" y="305" fill="#1c2838" font-size="11" font-weight="700">&bull; Validated KYDAR Ext AUROC = 0.857&ndash;0.918</text>
        <text x="38" y="324" fill="#1c2838" font-size="11" font-weight="700">&bull; Moffitt FISH/WES Genomic Wiring (n=708)</text>

        <!-- Track C (Center Gold Standard) -->
        <rect x="380" y="220" width="400" height="122" rx="10" fill="#e7f6f1" stroke="#0f8b6d" stroke-width="2.5"/>
        <rect x="380" y="220" width="400" height="28" rx="8" fill="#0f8b6d"/>
        <text x="580" y="239" text-anchor="middle" fill="#fff" font-size="12" font-weight="700">TRACK C: Dual Tumor + BME CITE/Flow (GOLD STANDARD)</text>
        <text x="394" y="268" fill="#14284b" font-size="11" font-weight="700">&bull; Zero-Shot Tumor + BME Fusion: AUROC = 0.958 (p=0.0027)</text>
        <text x="394" y="287" fill="#b92c2c" font-size="11" font-weight="700">&bull; #1 Hit: BM NK Surface CD16hi % (AUROC=0.927, FDR=0.026)</text>
        <text x="394" y="305" fill="#5a6a7e" font-size="10.5">  Detects post-transcriptional ADAM17 CD16 shedding (FCGR3A mRNA=0.49!)</text>
        <text x="394" y="324" fill="#14284b" font-size="11" font-weight="700">&bull; Rotterdam Ext Validation: 42.1% NDMM ADCC-Impaired (Orthogonal to FISH)</text>

        <!-- Track B -->
        <rect x="811" y="220" width="325" height="122" rx="10" fill="#fff" stroke="#6f3fa0" stroke-width="2"/>
        <rect x="811" y="220" width="325" height="28" rx="8" fill="#6f3fa0"/>
        <text x="973" y="239" text-anchor="middle" fill="#fff" font-size="12" font-weight="700">TRACK B: Unsorted Whole-BM Bulk (&Delta; &le; 0.0)</text>
        <text x="825" y="268" fill="#1c2838" font-size="11" font-weight="700">&bull; TrackB BME Ridge / Dual ElasticNet</text>
        <text x="825" y="286" fill="#5a6a7e" font-size="10.5">  +Lymphoid NFKB2/RELB &minus;Prolif/MYC &minus;Myeloid cMo Inflammation</text>
        <text x="825" y="305" fill="#1c2838" font-size="11" font-weight="700">&bull; IFM2017-03 5&times;5 Nested CV = 0.708 (CR vs NR 0.801)</text>
        <text x="825" y="324" fill="#1c2838" font-size="11" font-weight="700">&bull; Zero-Shot Tier Stratification: 67% vs 23% vs 17%</text>

        <!-- Converge Arrows to Tier Stratification -->
        <line x1="186" y1="342" x2="430" y2="386" stroke="#466285" stroke-width="2" marker-end="url(#arr)"/>
        <line x1="580" y1="342" x2="580" y2="386" stroke="#466285" stroke-width="2" marker-end="url(#arr)"/>
        <line x1="973" y1="342" x2="730" y2="386" stroke="#466285" stroke-width="2" marker-end="url(#arr)"/>

        <!-- Risk Tier Banner -->
        <rect x="140" y="388" width="275" height="46" rx="8" fill="#e7f6f1" stroke="#0f8b6d" stroke-width="1.8"/>
        <text x="277" y="408" text-anchor="middle" fill="#0f8b6d" font-size="12" font-weight="800">TIER 1: High Sensitivity (Z &ge; +0.3)</text>
        <text x="277" y="425" text-anchor="middle" fill="#1c2838" font-size="10.5">80&ndash;90% Resp | Standard Dara/Isa Regimen</text>

        <rect x="442" y="388" width="276" height="46" rx="8" fill="#fef5e7" stroke="#c97a10" stroke-width="1.8"/>
        <text x="580" y="408" text-anchor="middle" fill="#c97a10" font-size="12" font-weight="800">TIER 2: Modifiable (&minus;0.3 to +0.3)</text>
        <text x="580" y="425" text-anchor="middle" fill="#1c2838" font-size="10.5">Optimize Partner Drug + Track Early MRD</text>

        <rect x="745" y="388" width="275" height="46" rx="8" fill="#fdecec" stroke="#b92c2c" stroke-width="1.8"/>
        <text x="882" y="408" text-anchor="middle" fill="#b92c2c" font-size="12" font-weight="800">TIER 3: High Resistance (Z &lt; &minus;0.3)</text>
        <text x="882" y="425" text-anchor="middle" fill="#1c2838" font-size="10.5">0&ndash;17% Resp | Mechanistic Rescue Below</text>

        <!-- Arrow to 6 Rescue Endotypes -->
        <line x1="580" y1="434" x2="580" y2="466" stroke="#b92c2c" stroke-width="2" marker-end="url(#arr)"/>
        <line x1="882" y1="434" x2="882" y2="466" stroke="#b92c2c" stroke-width="2" marker-end="url(#arr)"/>

        <!-- 6 Actionable Rescue Boxes -->
        <rect x="20" y="470" width="180" height="148" rx="8" fill="#fff" stroke="#c0392b" stroke-width="1.5"/>
        <text x="110" y="490" text-anchor="middle" fill="#c0392b" font-size="11" font-weight="800">1. 1q21+ / FOXM1</text>
        <text x="30" y="510" fill="#1c2838" font-size="9.8">&bull; FISH 1q21+ (AUROC 0.75)</text>
        <text x="30" y="526" fill="#1c2838" font-size="9.8">&bull; CoMMpass OS HR=2.11</text>
        <text x="30" y="548" fill="#0f8b6d" font-size="10" font-weight="700">RESCUE:</text>
        <text x="30" y="564" fill="#1c2838" font-size="9.8">&rarr; Isatuximab (Direct ROS)</text>
        <text x="30" y="579" fill="#1c2838" font-size="9.8">&rarr; DARA+BTZ (45%) / KPT (51%)</text>
        <text x="30" y="594" fill="#1c2838" font-size="9.8">&rarr; Panobinostat (&rho;=+0.38**)</text>

        <rect x="208" y="470" width="180" height="148" rx="8" fill="#fff" stroke="#6f3fa0" stroke-width="1.5"/>
        <text x="298" y="490" text-anchor="middle" fill="#6f3fa0" font-size="11" font-weight="800">2. EZH2 / KDM6A</text>
        <text x="218" y="510" fill="#1c2838" font-size="9.8">&bull; KYDAR q90 AUROC=0.918</text>
        <text x="218" y="526" fill="#1c2838" font-size="9.8">&bull; KDM6A mut d=+0.94*</text>
        <text x="218" y="548" fill="#0f8b6d" font-size="10" font-weight="700">RESCUE:</text>
        <text x="218" y="564" fill="#1c2838" font-size="9.8">&rarr; Epigenetic Priming:</text>
        <text x="218" y="579" fill="#1c2838" font-size="9.8">  ATRA / EZH2i / HDACi</text>
        <text x="218" y="594" fill="#1c2838" font-size="9.8">  to restore CD38 chromatin</text>

        <rect x="396" y="470" width="180" height="148" rx="8" fill="#fff" stroke="#d35400" stroke-width="1.5"/>
        <text x="486" y="490" text-anchor="middle" fill="#d35400" font-size="11" font-weight="800">3. NK CD16 Shedding</text>
        <text x="406" y="510" fill="#1c2838" font-size="9.8">&bull; NK CD16hi &lt; 40% (FDR 0.026)</text>
        <text x="406" y="526" fill="#1c2838" font-size="9.8">&bull; 42.1% NDMM ADCC-low</text>
        <text x="406" y="548" fill="#0f8b6d" font-size="10" font-weight="700">RESCUE:</text>
        <text x="406" y="564" fill="#1c2838" font-size="9.8">&rarr; ADAM17i / non-cleavable</text>
        <text x="406" y="579" fill="#1c2838" font-size="9.8">  CD16 allogeneic NK</text>
        <text x="406" y="594" fill="#1c2838" font-size="9.8">&rarr; BCMA/GPRC5D Bispecific</text>

        <rect x="584" y="470" width="180" height="148" rx="8" fill="#fff" stroke="#2063a8" stroke-width="1.5"/>
        <text x="674" y="490" text-anchor="middle" fill="#2063a8" font-size="11" font-weight="800">4. BCL2 / t(11;14) / PPIA</text>
        <text x="594" y="510" fill="#1c2838" font-size="9.8">&bull; BCL2 Dara &rho;=&minus;0.28*</text>
        <text x="594" y="526" fill="#1c2838" font-size="9.8">&bull; t(11;14) UPR d=+0.50***</text>
        <text x="594" y="548" fill="#0f8b6d" font-size="10" font-weight="700">RESCUE:</text>
        <text x="594" y="564" fill="#1c2838" font-size="9.8">&rarr; Add Venetoclax (+0.26*)</text>
        <text x="594" y="579" fill="#1c2838" font-size="9.8">&rarr; DARA+VEN flip (+0.34)</text>
        <text x="594" y="594" fill="#1c2838" font-size="9.8">&rarr; PI/IMiD/KPT (PPIA +0.34*)</text>

        <rect x="772" y="470" width="180" height="148" rx="8" fill="#fff" stroke="#16a085" stroke-width="1.5"/>
        <text x="862" y="490" text-anchor="middle" fill="#16a085" font-size="11" font-weight="800">5. CD47 ADCP Escape</text>
        <text x="782" y="510" fill="#1c2838" font-size="9.8">&bull; Ex vivo Dara &rho;=&minus;0.285*</text>
        <text x="782" y="526" fill="#1c2838" font-size="9.8">&bull; KYDAR 82.6% selected up</text>
        <text x="782" y="548" fill="#0f8b6d" font-size="10" font-weight="700">RESCUE:</text>
        <text x="782" y="564" fill="#1c2838" font-size="9.8">&rarr; Anti-CD47 / SIRP&alpha;</text>
        <text x="782" y="579" fill="#1c2838" font-size="9.8">  macrophage co-blockade</text>
        <text x="782" y="594" fill="#1c2838" font-size="9.8">&rarr; Quadruplet PI backbone</text>

        <rect x="960" y="470" width="180" height="148" rx="8" fill="#fff" stroke="#7f8c8d" stroke-width="1.5"/>
        <text x="1050" y="490" text-anchor="middle" fill="#34495e" font-size="11" font-weight="800">6. t(4;14) CDC Escape</text>
        <text x="970" y="510" fill="#1c2838" font-size="9.8">&bull; t(4;14) &rarr; CD46/55/59</text>
        <text x="970" y="526" fill="#1c2838" font-size="9.8">  Cohen&#39;s d=+0.934***</text>
        <text x="970" y="548" fill="#0f8b6d" font-size="10" font-weight="700">RESCUE:</text>
        <text x="970" y="564" fill="#1c2838" font-size="9.8">&rarr; Avoid CDC monotherapy</text>
        <text x="970" y="579" fill="#1c2838" font-size="9.8">&rarr; ADCC + PI/OXPHOS</text>
        <text x="970" y="594" fill="#1c2838" font-size="9.8">  targeted quadruplet</text>
      </svg>
    </div>
  </section>

  <!-- ==================== TAB 3: MULTI-COHORT VALIDATION ==================== -->
  <section id="tab-validation" class="tab-panel">
    <div class="kpi-grid">
      <div class="kpi"><div class="k-val" style="color:var(--teal);">0.958</div><div class="k-lbl">Dual Tumor+BME Zero-Shot AUROC (IFM n=14)</div></div>
      <div class="kpi"><div class="k-val" style="color:var(--blue);">0.927</div><div class="k-lbl">NK Surface CD16hi AUROC (IFM n=21, FDR=0.026)</div></div>
      <div class="kpi"><div class="k-val" style="color:var(--purple);">0.918</div><div class="k-lbl">KYDAR External EZH2/PRC2 q90 AUROC (n=28)</div></div>
      <div class="kpi"><div class="k-val" style="color:var(--crimson);">100% / 95%</div><div class="k-lbl">Auto Purity Router Accuracy (Dual / Whole-BM)</div></div>
    </div>

    <div class="grid-2">
      <div class="card">
        <h2>Validated Benchmark Performance Across Tracks</h2>
        <div id="val-bars"></div>
      </div>
      <div class="card">
        <h2>Observed Clinical Response Rate by Predicted Risk Tier</h2>
        <div id="tier-table-wrap"></div>
      </div>
    </div>

    <div class="card">
      <h2>Explorer: 139 Validated Real Clinical Patients (IFM2017-03 + KYDAR + Moffitt)</h2>
      <div class="filter-bar">
        <select id="flt-cohort" onchange="renderPatientTable()">
          <option value="ALL">All Cohorts (139 patients)</option>
          <option value="IFM2017-03 Dual CITE-seq (n=14)">IFM2017-03 Dual CITE-seq (n=14)</option>
          <option value="KYDAR External Dara-KRd (n=28)">KYDAR External Dara-KRd (n=28)</option>
          <option value="IFM2017-03 Whole-BM Bulk (n=43)">IFM2017-03 Whole-BM Bulk (n=43)</option>
          <option value="Moffitt Tri-Modal Ex Vivo Dara (n=54)">Moffitt Tri-Modal Ex Vivo Dara (n=54)</option>
        </select>
        <select id="flt-tier" onchange="renderPatientTable()">
          <option value="ALL">All Risk Tiers</option>
          <option value="Tier 1">Tier 1: High Sensitivity</option>
          <option value="Tier 2">Tier 2: Intermediate</option>
          <option value="Tier 3">Tier 3: High Resistance Risk</option>
        </select>
        <input type="text" id="flt-search" placeholder="Search Patient ID or Endotype..." oninput="renderPatientTable()">
      </div>
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th>Cohort</th><th>Patient</th><th>Observed</th><th>Routed Track</th>
              <th>Score (0-100)</th><th>Risk Tier</th><th>Active Endotypes</th><th>Rescue Guidance</th>
            </tr>
          </thead>
          <tbody id="pt-tbody"></tbody>
        </table>
      </div>
    </div>
  </section>

  <!-- ==================== TAB 4: BATCH CSV SCORER ==================== -->
  <section id="tab-batch" class="tab-panel">
    <div class="card">
      <h2>Client-Side Batch Patient CSV Scorer (100% Local — Zero Data Uploaded)</h2>
      <p style="font-size:0.84rem; color:var(--muted); margin-bottom:12px;">
        Upload a CSV with one row per patient containing module Z-scores or clinical features (<code>sample_id, delta_purity, z_pos, z_neg, z_1q, z_prolif, z_oxphos, z_nfkb, z_cdc, z_upr, z_cd47, z_bcl2, nk_cd16_pct, fish_1q21, fish_t414, fish_t1114, mut_kdm6a</code>). For full gene-level RNA-seq count/FPKM matrices, run <code>Rscript scripts/14_cd38_dual_compartment_scorer.R --input expr.csv --out report.csv</code>.
      </p>
      <div class="btn-row" style="margin-bottom:14px;">
        <button class="btn secondary" onclick="downloadTemplateCSV()">Download Sample Input CSV Template</button>
      </div>
      <div class="dropzone" onclick="document.getElementById(\'csv-file\').click()">
        <strong>Click to Select Patient CSV File</strong>
        <p style="font-size:0.8rem; color:var(--muted); margin-top:4px;">Runs instantaneously inside your browser using the exact frozen multi-cohort decision logic.</p>
        <input type="file" id="csv-file" accept=".csv" style="display:none;" onchange="handleCSVUpload(event)">
      </div>
      <div id="batch-out" style="margin-top:16px; display:none;">
        <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:10px;">
          <strong id="batch-summary"></strong>
          <button class="btn" onclick="downloadBatchCSV()">Download Scored Decision Report (.CSV)</button>
        </div>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Patient</th><th>Track</th><th>Score</th><th>Risk Tier</th><th>Endotypes</th><th>Rescue Plan</th></tr></thead>
            <tbody id="batch-tbody"></tbody>
          </table>
        </div>
      </div>
    </div>
  </section>
</main>

<footer>
  Dual-Compartment Anti-CD38 Multi-Omics Research Framework (IFM2017-03 &middot; KYDAR &middot; Rotterdam NK &middot; Moffitt Tri-Modal &middot; MMRF-COMMPASS &middot; UAMS &middot; HOVON-65 &middot; GSE181277).<br>
  <strong>Research Use Only:</strong> Intended for translational biomarker research and clinical trial stratification design; not an FDA/CE-cleared standalone clinical diagnostic.
</footer>

<script>
const EMBEDDED_DASH = __DASH_JSON__;
const REAL_PATIENTS = __PATIENTS_JSON__;

let currentTrack = "TRACK_C_DUAL_CITE_FLOW";
let lastResultObj = null;
let lastBatchRows = [];

function normalCDF(x) {
  const t = 1 / (1 + 0.2316419 * Math.abs(x));
  const d = 0.3989423 * Math.exp(-x * x / 2);
  let p = d * t * (0.3193815 + t * (-0.3565638 + t * (1.781478 + t * (-1.821256 + t * 1.330274))));
  return x > 0 ? 1 - p : p;
}

function switchTab(id, btn) {
  document.querySelectorAll(".tab-panel").forEach(el => el.classList.remove("active"));
  document.querySelectorAll(".tab-btn").forEach(el => el.classList.remove("active"));
  document.getElementById("tab-" + id).classList.add("active");
  btn.classList.add("active");
}

function setTrack(tr) {
  currentTrack = tr;
  document.querySelectorAll(".track-opt").forEach(el => el.classList.remove("selected"));
  const el = document.getElementById("opt-" + tr);
  if (el) el.classList.add("selected");
  recalc();
}

function onPurityMove() {
  const dp = parseFloat(document.getElementById("in-purity").value);
  if (currentTrack !== "TRACK_C_DUAL_CITE_FLOW") {
    if (dp >= 0.5) setTrack("TRACK_A_CD138_ENRICHED");
    else if (dp <= 0.0) setTrack("TRACK_B_WHOLE_BM");
  }
  recalc();
}

const PRESETS = {
  ifm_cr: {
    track: "TRACK_C_DUAL_CITE_FLOW", purity: 2.95,
    pos: 1.0, neg: -0.6, q1: -0.7, prolif: -0.6, oxphos: -0.5, nfkb: -0.7, cdc: -0.3, upr: -0.4, cd47: -0.4, bcl2: -0.3,
    f1q: false, f414: false, f1114: false, f17p: false, kdm6a: false,
    nk16: 66, nkz: 0.8, bmnfkb: 0.7, mye: -0.6
  },
  ifm_cd16_nr: {
    track: "TRACK_C_DUAL_CITE_FLOW", purity: 2.8,
    pos: 0.9, neg: -0.3, q1: -0.4, prolif: -0.5, oxphos: -0.3, nfkb: -0.5, cdc: -0.1, upr: -0.2, cd47: 0.1, bcl2: 0.0,
    f1q: false, f414: false, f1114: false, f17p: false, kdm6a: false,
    nk16: 26, nkz: -1.1, bmnfkb: -0.4, mye: 0.8
  },
  kydar_ezh2_nr: {
    track: "TRACK_A_CD138_ENRICHED", purity: 3.2,
    pos: -0.9, neg: 1.8, q1: 1.6, prolif: 1.7, oxphos: 1.1, nfkb: 0.9, cdc: 0.4, upr: 0.8, cd47: 0.6, bcl2: 0.2,
    f1q: true, f414: false, f1114: false, f17p: true, kdm6a: true,
    nk16: 45, nkz: 0.0, bmnfkb: 0.0, mye: 0.0
  },
  moffitt_t414: {
    track: "TRACK_A_CD138_ENRICHED", purity: 3.0,
    pos: 0.1, neg: 0.8, q1: 0.9, prolif: 0.6, oxphos: 1.0, nfkb: -0.4, cdc: 1.5, upr: 0.5, cd47: 1.2, bcl2: 0.1,
    f1q: false, f414: true, f1114: false, f17p: false, kdm6a: false,
    nk16: 50, nkz: 0.1, bmnfkb: 0.0, mye: 0.0
  },
  rotterdam_t1114: {
    track: "TRACK_C_DUAL_CITE_FLOW", purity: 2.7,
    pos: 0.2, neg: 0.5, q1: 0.0, prolif: -0.2, oxphos: -0.2, nfkb: -0.2, cdc: 0.0, upr: 1.2, cd47: 0.3, bcl2: 1.6,
    f1q: false, f414: false, f1114: true, f17p: false, kdm6a: false,
    nk16: 31, nkz: -0.9, bmnfkb: -0.3, mye: 0.3
  },
  wholebm_nr: {
    track: "TRACK_B_WHOLE_BM", purity: -2.85,
    pos: 0.0, neg: 0.2, q1: 0.4, prolif: 1.3, oxphos: 0.4, nfkb: 0.2, cdc: 0.1, upr: 0.2, cd47: 0.2, bcl2: 0.0,
    f1q: false, f414: false, f1114: false, f17p: false, kdm6a: false,
    nk16: 32, nkz: -0.7, bmnfkb: -1.2, mye: 1.4
  }
};

function loadPreset(key, btn) {
  const p = PRESETS[key];
  document.querySelectorAll(".preset-btn").forEach(b => b.classList.remove("active-preset"));
  if (btn) btn.classList.add("active-preset");
  document.getElementById("in-purity").value = p.purity;
  document.getElementById("in-pos").value = p.pos;
  document.getElementById("in-neg").value = p.neg;
  document.getElementById("in-1q").value = p.q1;
  document.getElementById("in-prolif").value = p.prolif;
  document.getElementById("in-oxphos").value = p.oxphos;
  document.getElementById("in-nfkb").value = p.nfkb;
  document.getElementById("in-cdc").value = p.cdc;
  document.getElementById("in-upr").value = p.upr;
  document.getElementById("in-cd47").value = p.cd47;
  document.getElementById("in-bcl2").value = p.bcl2;
  document.getElementById("chk-1q21").checked = p.f1q;
  document.getElementById("chk-t414").checked = p.f414;
  document.getElementById("chk-t1114").checked = p.f1114;
  document.getElementById("chk-del17p").checked = p.f17p;
  document.getElementById("chk-kdm6a").checked = p.kdm6a;
  document.getElementById("in-nk16").value = p.nk16;
  document.getElementById("in-nkz").value = p.nkz;
  document.getElementById("in-bmnfkb").value = p.bmnfkb;
  document.getElementById("in-mye").value = p.mye;
  setTrack(p.track);
}

function scoreLogic(inp) {
  const tumorZ = (inp.pos - inp.neg - inp.q1 - inp.prolif - inp.oxphos - inp.nfkb) / 6.0;
  const nk16Z  = ((inp.nk16 / 100.0) - 0.455) / 0.205;
  let bmeZ = 0;
  let compZ = 0;

  if (inp.track === "TRACK_A_CD138_ENRICHED") {
    bmeZ = 0;
    compZ = tumorZ;
  } else if (inp.track === "TRACK_B_WHOLE_BM") {
    bmeZ = (inp.bmnfkb + inp.bmnfkb - inp.prolif - inp.mye - 0.5 * inp.mye + 0.5 * inp.nkz) / 5.0;
    compZ = bmeZ;
  } else {
    bmeZ = 0.65 * nk16Z + 0.35 * inp.nkz;
    compZ = 0.5 * tumorZ + 0.5 * bmeZ;
  }

  const endotypes = [];
  const rescues = [];

  if (inp.track !== "TRACK_B_WHOLE_BM") {
    if (inp.q1 >= 0.75 || inp.f1q) {
      endotypes.push({ label: "1q21+ / FOXM1 Direct-Death Resistance", cls: "" });
      rescues.push({
        title: "Prioritize Isatuximab or Direct-Cytotoxic Backbone (DARA+BTZ / DARA+Selinexor / HDACi)",
        body: "Daratumumab fails to neutralize 1q+/FOXM1 mortality (CoMMpass HR=1.99; Moffitt OS HR=1.80) and reduces ex vivo mono killing (2.1% vs 6.5%). Isatuximab induces FOXM1-axis direct ROS/lysosomal death; ex vivo rescue reaches 45.2% with DARA+BTZ, 50.7% with DARA+Selinexor, and Panobinostat strongly sensitizes 1q+/FOXM1 tumors.",
        ev: "Evidence: Moffitt FISH 1q21+ AUROC=0.750 (p<1e-16); Panobinostat rho=+0.380 (p=5.3e-5); KYDAR q90 AUROC=0.878"
      });
    }
    if (inp.neg >= 0.75 || inp.kdm6a) {
      endotypes.push({ label: "Epigenetic CD38 Repression (EZH2/PRC2 / KDM6A)", cls: "purple" });
      rescues.push({
        title: "Epigenetic CD38 Priming (ATRA / EZH2i / HDACi) Concurrent or Prior to Anti-CD38",
        body: "PRC2/EZH2 epigenetic repressors drive primary Dara-KRd resistance and are genetically activated by KDM6A loss-of-function mutations. Epigenetic priming restores CD38 transcription and chromatin accessibility.",
        ev: "Evidence: KYDAR External EZH2/PRC2 q90 AUROC=0.918 (FDR=0.0080); Moffitt WES KDM6A mut -> EZH2/PRC2 d=+0.943 (FDR=0.019)"
      });
    }
    if (inp.cdc >= 0.75 || inp.f414) {
      endotypes.push({ label: "Complement CDC Escape (t(4;14) / CD46-55-59)", cls: "" });
      rescues.push({
        title: "Avoid CDC-Reliant Monotherapy; Anchor on Proteasome Inhibitor + ADCC Backbone",
        body: "t(4;14) myeloma strongly upregulates complement regulatory proteins (CD46/CD55/CD59) and OXPHOS, collapsing ex vivo single-agent Dara killing to 0.47%.",
        ev: "Evidence: Moffitt FISH t(4;14) -> CDC Inhibitors d=+0.934 (FDR=1.5e-4) & OXPHOS d=+0.607"
      });
    }
    if (inp.cd47 >= 0.75) {
      endotypes.push({ label: "Macrophage ADCP Escape (CD47-High)", cls: "" });
      rescues.push({
        title: "Macrophage Checkpoint Co-Blockade (Anti-CD47 / SIRPalpha) or Non-ADCP Quadruplet",
        body: "Elevated CD47 suppresses ex vivo single-agent daratumumab killing and undergoes strong in vivo clonal selection in 82.6% of KYDAR patients.",
        ev: "Evidence: Moffitt Ex Vivo Dara CD47 rho=-0.285 (p=0.037); KYDAR paired selection FDR=0.0014"
      });
    }
    if (inp.bcl2 >= 0.75 || inp.f1114 || inp.upr >= 0.85) {
      endotypes.push({ label: "BCL2 / t(11;14) / UPR-PPIA Endotype", cls: "purple" });
      rescues.push({
        title: "Venetoclax Combination (BCL2 Flip) or PI/IMiD/Selinexor Intensification (PPIA Flip)",
        body: "BCL2 blocks single-agent Dara killing yet flips to sensitizing under Venetoclax & DARA+Venetoclax; PPIA flips to sensitizing across BTZ/LEN/POM/Panobinostat/Selinexor. Verify BM NK ADCC status (lowest in t(11;14)).",
        ev: "Evidence: Moffitt BCL2 Dara -0.28* -> Ven +0.26* / DARA+VEN +0.34; t(11;14)->UPR d=+0.50***; Rotterdam t(11;14) NK=-0.56"
      });
    }
    if (inp.nfkb >= 0.85) {
      endotypes.push({ label: "Tumor-Intrinsic NF-kB Survival Activation", cls: "" });
      rescues.push({
        title: "Proteasome Inhibitor Backbone (BTZ / CFZ) to Block NF-kB Escape",
        body: "Tumor-intrinsic NF-kB programs are positively selected in 91.3% of Dara-KRd survivors and drive IFM2017-03 MMPC resistance (AUC=1.00).",
        ev: "Evidence: KYDAR paired selection 91.3% (FDR=0.0003); Pre-CD38 UAMS null (OS24 AUC=0.532)"
      });
    }
  }

  if (inp.track === "TRACK_C_DUAL_CITE_FLOW" && (inp.nk16 < 40 || inp.nkz < -0.35)) {
    endotypes.push({ label: "BM NK Surface CD16 Shedding / ADCC Collapse (CD16hi=" + inp.nk16 + "%)", cls: "" });
    rescues.push({
      title: "Overcome Fc-gamma-RIIIa Loss: ADAM17 Inhibition, Non-Cleavable CD16 NK, or T-Cell Bispecific",
      body: "Post-transcriptional loss of surface CD16 on BM NK cells is the #1 BME predictor of primary Dara-Len failure despite intact tumor biology and unchanged FCGR3A mRNA. Present in 42.1% of untreated NDMM orthogonal to FISH risk.",
      ev: "Evidence: IFM2017-03 85k CITE-seq NK_pct_CD16hi AUROC=0.927 (FDR=0.0258, LOPOCV=0.873); Rotterdam CD56dim AUROC=1.000"
    });
  }

  if (inp.track === "TRACK_B_WHOLE_BM") {
    if (inp.mye >= 0.75) {
      endotypes.push({ label: "Immunosuppressive Myeloid / cMo Expansion in Whole-BM", cls: "" });
      rescues.push({
        title: "Verify BM NK Surface CD16% by Flow & Escalate to Quadruplet / Bispecific Backup",
        body: "Classical monocyte expansion (26.4% vs 14.1% in NR) suppresses lymphoid/NK ADCC competence in unsorted marrow.",
        ev: "Evidence: IFM2017-03 Whole-BM TrackB Ridge Nested CV=0.708; Dual RF CR vs NR=0.801"
      });
    }
    if (inp.prolif >= 0.75) {
      endotypes.push({ label: "High Proliferation / MYC Burden", cls: "" });
      rescues.push({
        title: "Avoid Doublet De-Escalation; Use Quadruplet (Dara-KRd / Isa-VRd)",
        body: "Proliferation/MYC is selected in 92% of IFM nested-CV folds (weight -0.271) and predicts universal high-risk progression.",
        ev: "Evidence: IFM Dual ENet 92% fold stability; CoMMpass HR=2.02 (p=9.2e-8)"
      });
    }
    if (inp.bmnfkb <= -0.75) {
      endotypes.push({ label: "Depleted Whole-BM Lymphoid Homeostasis (Low NFKB2/RELB)", cls: "purple" });
      rescues.push({
        title: "Early MRD-Adapted Switch / T-Cell Redirecting Intensification",
        body: "Low whole-BM NFKB2/RELB reflects depleted T/NK lymphoid marrow compartment (distinct from tumor-intrinsic NF-kB).",
        ev: "Evidence: IFM2017-03 Whole-BM NFKB2/RELB FDR=0.026 (AUROC 0.80); Simpson Paradox verified across 8 lineages"
      });
    }
  }

  // Override tier downward if severe NK CD16 shedding occurs in Dual Track even when tumor looks good (mirrors real patient A026004!)
  let score100 = Math.round(normalCDF(compZ) * 1000) / 10;
  let tier = "Tier 1: High Predicted Anti-CD38 Sensitivity";
  let tierCls = "tier1";
  if (compZ < -0.30 || (inp.track === "TRACK_C_DUAL_CITE_FLOW" && inp.nk16 < 30)) {
    tier = "Tier 3: High Primary Resistance Risk";
    tierCls = "tier3";
  } else if (compZ < 0.30 || (inp.track === "TRACK_C_DUAL_CITE_FLOW" && inp.nk16 < 40)) {
    tier = "Tier 2: Intermediate / Modifiable Sensitivity";
    tierCls = "tier2";
  }

  if (endotypes.length === 0) {
    endotypes.push({ label: "No Dominant Resistance Endotype Triggered", cls: "ok" });
    rescues.push({
      title: "Standard Anti-CD38 Frontline Regimen Expected to Perform Favorably",
      body: "Both tumor-intrinsic escape programs and effector competence are favorable. Proceed with standard anti-CD38 combination (Dara-Rd / Dara-VRd / Isa-VRd) and monitor MRD.",
      ev: "Evidence: Tier 1 clinical trial response rate: 80.0% CR (IFM Dual14), 90.0% Resp (KYDAR Ext), 66.7% Resp (IFM Whole-BM)"
    });
  }

  return { tumorZ, bmeZ, compZ, score100, tier, tierCls, endotypes, rescues };
}

function recalc() {
  const inp = {
    track: currentTrack,
    purity: parseFloat(document.getElementById("in-purity").value),
    pos: parseFloat(document.getElementById("in-pos").value),
    neg: parseFloat(document.getElementById("in-neg").value),
    q1: parseFloat(document.getElementById("in-1q").value),
    prolif: parseFloat(document.getElementById("in-prolif").value),
    oxphos: parseFloat(document.getElementById("in-oxphos").value),
    nfkb: parseFloat(document.getElementById("in-nfkb").value),
    cdc: parseFloat(document.getElementById("in-cdc").value),
    upr: parseFloat(document.getElementById("in-upr").value),
    cd47: parseFloat(document.getElementById("in-cd47").value),
    bcl2: parseFloat(document.getElementById("in-bcl2").value),
    f1q: document.getElementById("chk-1q21").checked,
    f414: document.getElementById("chk-t414").checked,
    f1114: document.getElementById("chk-t1114").checked,
    f17p: document.getElementById("chk-del17p").checked,
    kdm6a: document.getElementById("chk-kdm6a").checked,
    nk16: parseFloat(document.getElementById("in-nk16").value),
    nkz: parseFloat(document.getElementById("in-nkz").value),
    bmnfkb: parseFloat(document.getElementById("in-bmnfkb").value),
    mye: parseFloat(document.getElementById("in-mye").value)
  };

  const fmtZ = v => (v >= 0 ? "+" : "") + v.toFixed(1);
  document.getElementById("val-purity").textContent = (inp.purity >= 0 ? "+" : "") + inp.purity.toFixed(2) + (inp.purity >= 0.5 ? " (CD138+ Enriched)" : (inp.purity <= 0 ? " (Unsorted Whole-BM)" : " (Borderline)"));
  document.getElementById("val-pos").textContent = fmtZ(inp.pos);
  document.getElementById("val-neg").textContent = fmtZ(inp.neg);
  document.getElementById("val-1q").textContent = fmtZ(inp.q1);
  document.getElementById("val-prolif").textContent = fmtZ(inp.prolif);
  document.getElementById("val-oxphos").textContent = fmtZ(inp.oxphos);
  document.getElementById("val-nfkb").textContent = fmtZ(inp.nfkb);
  document.getElementById("val-cdc").textContent = fmtZ(inp.cdc);
  document.getElementById("val-upr").textContent = fmtZ(inp.upr);
  document.getElementById("val-cd47").textContent = fmtZ(inp.cd47);
  document.getElementById("val-bcl2").textContent = fmtZ(inp.bcl2);
  document.getElementById("val-nk16").textContent = inp.nk16 + "%";
  document.getElementById("val-nkz").textContent = fmtZ(inp.nkz);
  document.getElementById("val-bmnfkb").textContent = fmtZ(inp.bmnfkb);
  document.getElementById("val-mye").textContent = fmtZ(inp.mye);

  // Guardrail banner
  const gb = document.getElementById("guardrail-banner");
  if (inp.track === "TRACK_A_CD138_ENRICHED") {
    gb.className = "guardrail-box";
    gb.innerHTML = "<strong>Simpson&#39;s Paradox Guardrail ACTIVE (Track A — CD138+ Enriched):</strong> Whole-BM <code>NFKB2/RELB</code> positive linear weights are BLOCKED. Scoring uses zero-shot Tumor-Intrinsic modules + FISH/WES drivers.";
  } else if (inp.track === "TRACK_B_WHOLE_BM") {
    gb.className = "guardrail-box warn";
    gb.innerHTML = "<strong>Whole-BM Bulk Mode ACTIVE (Track B):</strong> Lymphoid <code>NFKB2/RELB</code> homeostasis &amp; myeloid inflammation are weighted. Do NOT apply these weights to CD138-sorted samples; recommend paired flow NK CD16% check.";
  } else {
    gb.className = "guardrail-box";
    gb.innerHTML = "<strong>Gold-Standard Dual-Compartment Mode ACTIVE (Track C):</strong> Integrates purified tumor escape modules with bone marrow NK surface CD16 (Fc&gamma;RIIIa) competence (IFM2017-03 validated AUROC = 0.958).";
  }

  const res = scoreLogic(inp);
  lastResultObj = { input: inp, output: res };

  const hero = document.getElementById("hero-card");
  hero.className = "score-hero " + res.tierCls;
  document.getElementById("out-tier").textContent = res.tier;
  document.getElementById("out-score").textContent = res.score100.toFixed(1);
  document.getElementById("out-sub").textContent =
    "Track: " + inp.track.replace(/_/g, " ") + " | Tumor Z = " + fmtZ(res.tumorZ) + " | BME Z = " + fmtZ(res.bmeZ) + " | Composite Z = " + fmtZ(res.compZ);

  // Move quadrant point
  const clamp = (v, lo, hi) => Math.max(lo, Math.min(hi, v));
  const cx = 240 + clamp(res.tumorZ, -2.0, 2.0) * 90;
  const cy = 100 - clamp(res.bmeZ, -2.0, 2.0) * 38;
  document.getElementById("pt-dot").setAttribute("cx", cx.toFixed(1));
  document.getElementById("pt-dot").setAttribute("cy", cy.toFixed(1));
  document.getElementById("pt-halo").setAttribute("cx", cx.toFixed(1));
  document.getElementById("pt-halo").setAttribute("cy", cy.toFixed(1));
  const lx = cx > 345 ? cx - 84 : cx + 11;
  document.getElementById("pt-lbl").setAttribute("x", lx.toFixed(1));
  document.getElementById("pt-lbl").setAttribute("y", (cy + 4).toFixed(1));

  // Endotypes
  document.getElementById("out-endotypes").innerHTML = res.endotypes
    .map(e => `<span class="endo-chip ${e.cls}">${e.label}</span>`).join("");

  // Rescues
  document.getElementById("out-rescues").innerHTML = res.rescues
    .map(r => `<div class="rescue-item"><strong>${r.title}</strong><div>${r.body}</div><div class="rescue-ev">${r.ev}</div></div>`).join("");
}

function downloadCurrentReport() {
  if (!lastResultObj) return;
  const blob = new Blob([JSON.stringify(lastResultObj, null, 2)], { type: "application/json" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = "antiCD38_patient_decision_report.json";
  a.click();
}

// Render Tab 3 Validation Benchmarks & Real Patients
function initValidationTab() {
  const vb = document.getElementById("val-bars");
  vb.innerHTML = EMBEDDED_DASH.validation_summary.map(v => `
    <div style="margin-bottom:12px;">
      <div style="display:flex; justify-content:space-between; font-size:0.82rem;">
        <strong>${v.cohort}</strong>
        <span style="font-family:monospace; font-weight:800; color:var(--navy);">AUROC = ${v.auroc.toFixed(3)}</span>
      </div>
      <div style="font-size:0.74rem; color:var(--muted);">${v.track} &middot; ${v.note}</div>
      <div class="bar-track"><div class="bar-fill" style="width:${(v.auroc * 100).toFixed(1)}%;"></div></div>
    </div>
  `).join("");

  const tt = document.getElementById("tier-table-wrap");
  tt.innerHTML = `<table><thead><tr><th>Clinical Trial Cohort</th><th>Predicted Tier</th><th>n</th><th>Observed Resp Rate</th></tr></thead><tbody>` +
    EMBEDDED_DASH.tier_summary.map(t => {
      const col = t.risk_tier.startsWith("Tier 1") ? "var(--teal)" : (t.risk_tier.startsWith("Tier 2") ? "var(--amber)" : "var(--crimson)");
      return `<tr><td><strong>${t.cohort}</strong></td><td style="color:${col}; font-weight:700;">${t.risk_tier.split(":")[0]}</td><td>${t.n}</td><td><strong>${t.resp_rate_pct}%</strong> (${t.responders}/${t.n})</td></tr>`;
    }).join("") + `</tbody></table>`;

  renderPatientTable();
}

function renderPatientTable() {
  const coh = document.getElementById("flt-cohort").value;
  const tier = document.getElementById("flt-tier").value;
  const q = document.getElementById("flt-search").value.toLowerCase();
  const rows = REAL_PATIENTS.filter(r => {
    if (coh !== "ALL" && r.cohort !== coh) return false;
    if (tier !== "ALL" && !String(r.risk_tier).startsWith(tier)) return false;
    if (q && !(String(r.sample_id).toLowerCase().includes(q) || String(r.active_endotypes).toLowerCase().includes(q) || String(r.rescue_guidance).toLowerCase().includes(q))) return false;
    return true;
  });
  document.getElementById("pt-tbody").innerHTML = rows.map(r => {
    const col = String(r.risk_tier).startsWith("Tier 1") ? "var(--teal)" : (String(r.risk_tier).startsWith("Tier 2") ? "var(--amber)" : "var(--crimson)");
    return `<tr>
      <td>${r.cohort}</td>
      <td><strong>${r.sample_id}</strong></td>
      <td>${r.observed_outcome}</td>
      <td><code>${r.routed_track.replace("TRACK_","")}</code></td>
      <td><strong>${r.sensitivity_0_100}</strong></td>
      <td style="color:${col}; font-weight:700;">${String(r.risk_tier).split(":")[0]}</td>
      <td>${r.active_endotypes}</td>
      <td>${r.rescue_guidance}</td>
    </tr>`;
  }).join("");
}

// Tab 4: Local Batch CSV Scorer
function downloadTemplateCSV() {
  const txt = [
    "sample_id,delta_purity,z_pos,z_neg,z_1q,z_prolif,z_oxphos,z_nfkb,z_cdc,z_upr,z_cd47,z_bcl2,nk_cd16_pct,nk_z,bm_nfkb_z,mye_z,fish_1q21,fish_t414,fish_t1114,mut_kdm6a",
    "PT_001_Optimal,3.1,1.1,-0.5,-0.6,-0.5,-0.4,-0.6,-0.2,-0.3,-0.4,-0.2,65,0.7,0.6,-0.5,0,0,0,0",
    "PT_002_NK_Shedding,2.8,0.8,-0.2,-0.3,-0.4,-0.2,-0.4,0.0,-0.1,0.1,0.0,24,-1.0,-0.3,0.7,0,0,0,0",
    "PT_003_1q21_KDM6A,3.0,-0.8,1.7,1.5,1.6,0.9,0.7,0.3,0.6,0.5,0.1,,0,0,0,1,0,0,1",
    "PT_004_WholeBM_NR,-2.9,0,0,0,1.4,0,0,0,0,0,0,, -0.6,-1.3,1.5,0,0,0,0"
  ].join("\n");
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([txt], { type: "text/csv" }));
  a.download = "antiCD38_batch_input_template.csv";
  a.click();
}

function handleCSVUpload(ev) {
  const file = ev.target.files[0];
  if (!file) return;
  const reader = new FileReader();
  reader.onload = function(e) {
    const lines = e.target.result.trim().split(/\r?\n/);
    const headers = lines[0].split(",").map(s => s.trim());
    lastBatchRows = [];
    for (let i = 1; i < lines.length; i++) {
      if (!lines[i].trim()) continue;
      const vals = lines[i].split(",").map(s => s.trim());
      const obj = {};
      headers.forEach((h, idx) => obj[h] = vals[idx] || "");
      const num = (k, def = 0) => (obj[k] !== "" && !isNaN(parseFloat(obj[k]))) ? parseFloat(obj[k]) : def;
      const hasNK = obj.nk_cd16_pct !== "" && !isNaN(parseFloat(obj.nk_cd16_pct));
      const dp = num("delta_purity", 2.0);
      const tr = hasNK ? "TRACK_C_DUAL_CITE_FLOW" : (dp >= 0.5 ? "TRACK_A_CD138_ENRICHED" : "TRACK_B_WHOLE_BM");
      const res = scoreLogic({
        track: tr, purity: dp,
        pos: num("z_pos"), neg: num("z_neg"), q1: num("z_1q"), prolif: num("z_prolif"),
        oxphos: num("z_oxphos"), nfkb: num("z_nfkb"), cdc: num("z_cdc"), upr: num("z_upr"),
        cd47: num("z_cd47"), bcl2: num("z_bcl2"),
        f1q: num("fish_1q21") === 1, f414: num("fish_t414") === 1, f1114: num("fish_t1114") === 1,
        f17p: num("fish_del17p") === 1, kdm6a: num("mut_kdm6a") === 1,
        nk16: hasNK ? parseFloat(obj.nk_cd16_pct) : 50,
        nkz: num("nk_z"), bmnfkb: num("bm_nfkb_z"), mye: num("mye_z")
      });
      lastBatchRows.push({
        sample_id: obj.sample_id || ("Row_" + i),
        routed_track: tr,
        sensitivity_0_100: res.score100,
        risk_tier: res.tier,
        endotypes: res.endotypes.map(x => x.label).join(" | "),
        rescue: res.rescues.map(x => x.title).join(" ; ")
      });
    }
    document.getElementById("batch-out").style.display = "block";
    document.getElementById("batch-summary").textContent = "Scored " + lastBatchRows.length + " patient(s) locally with zero external upload.";
    document.getElementById("batch-tbody").innerHTML = lastBatchRows.map(r =>
      `<tr><td><strong>${r.sample_id}</strong></td><td><code>${r.routed_track}</code></td><td><strong>${r.sensitivity_0_100}</strong></td><td>${r.risk_tier}</td><td>${r.endotypes}</td><td>${r.rescue}</td></tr>`
    ).join("");
  };
  reader.readAsText(file);
}

function downloadBatchCSV() {
  if (!lastBatchRows.length) return;
  const cols = ["sample_id","routed_track","sensitivity_0_100","risk_tier","endotypes","rescue"];
  const esc = v => "\"" + String(v).replace(/"/g, "\"\"") + "\"";
  const csv = [cols.join(",")].concat(lastBatchRows.map(r => cols.map(c => esc(r[c])).join(","))).join("\n");
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([csv], { type: "text/csv" }));
  a.download = "antiCD38_batch_decision_reports.csv";
  a.click();
}

// Initialize
initValidationTab();
loadPreset("ifm_cr", document.querySelector(".preset-btn"));
</script>
</body>
</html>
'

html_final <- sub("__DASH_JSON__", dash_json_str, html_template, fixed = TRUE)
html_final <- sub("__PATIENTS_JSON__", patients_json_str, html_final, fixed = TRUE)

writeLines(html_final, "results/CD38_DualCompartment_Clinical_Decision_Tool.html", useBytes = TRUE)
cat(sprintf("Interactive Clinical Decision Tool saved to results/CD38_DualCompartment_Clinical_Decision_Tool.html (%.1f KB)!\n",
            file.info("results/CD38_DualCompartment_Clinical_Decision_Tool.html")$size / 1024))
