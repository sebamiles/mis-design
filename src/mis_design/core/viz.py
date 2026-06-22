"""3D visualization utilities for protein structures.

Generates interactive HTML viewers using **3Dmol.js** (the same library
used by py3Dmol in the notebook) with controls: representation type,
per-segment color pickers, spin, screenshot, reset.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Optional


def build_ngl_viewer_html(
    pdb_content: str,
    chain_id: str = "A",
    mis_sequences: Optional[list[tuple[int, int]]] = None,
    mis_colors: Optional[list[str]] = None,
    loop_sequences: Optional[list[tuple[int, int]]] = None,
    title: str = "MIS Design Viewer",
) -> str:
    """Build an interactive 3Dmol.js viewer HTML page.

    Uses the same library (3Dmol.js) as py3Dmol in the notebook — known
    to work reliably.  Renders the whole chain in white, then overlays
    MIS segments in bright colors with start/end markers.
    If loop_sequences are provided, they are shown in orange.

    Args:
        pdb_content: Full PDB file content as string.
        chain_id: Primary chain identifier.
        mis_sequences: Optional list of (start, end) residue ranges.
        mis_colors: Colors for each MIS sequence.
        title: Page title.

    Returns:
        HTML string.
    """
    if mis_colors is None:
        mis_colors = [
            "red", "lime", "blue", "yellow", "magenta", "cyan",
            "orange", "purple", "pink", "brown",
        ]

    mis_data_json = json.dumps(mis_sequences or [])
    mis_colors_json = json.dumps(mis_colors)
    has_mis = "true" if mis_sequences else "false"
    loop_data_json = json.dumps(loop_sequences or [])

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{title}</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<script src="https://3dmol.org/build/3Dmol.js"></script>
<style>
* {{ margin:0; padding:0; box-sizing:border-box; }}
body {{ font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,sans-serif; background:#1a1a2e; color:#eee; overflow:hidden; }}
#viewer {{ width:100vw; height:100vh; position:relative; }}
#ctrl {{ position:absolute; top:10px; left:10px; z-index:100; background:rgba(0,0,0,0.85); border-radius:8px; padding:12px; min-width:230px; max-height:90vh; overflow-y:auto; font-size:13px; border:1px solid #333; }}
#ctrl h3 {{ margin:0 0 8px 0; font-size:14px; color:#4fc3f7; border-bottom:1px solid #444; padding-bottom:4px; }}
#ctrl h4 {{ margin:10px 0 4px 0; font-size:11px; color:#999; text-transform:uppercase; letter-spacing:0.5px; }}
.btn {{ display:inline-block; padding:4px 10px; margin:2px; background:#2196f3; color:#fff; border:none; border-radius:3px; cursor:pointer; font-size:12px; }}
.btn:hover {{ background:#1976d2; }}
select {{ width:100%; padding:4px; margin:2px 0 6px 0; background:#333; color:#eee; border:1px solid #555; border-radius:3px; font-size:12px; }}
#info {{ position:absolute; bottom:10px; left:10px; background:rgba(0,0,0,0.7); padding:4px 10px; border-radius:4px; font-size:11px; color:#888; z-index:100; }}
</style>
</head>
<body>
<div id="viewer"></div>
<div id="ctrl">
<h3>MIS Viewer</h3>
<h4>Style</h4>
<select id="sRep">
  <option value="cartoon">Cartoon</option>
  <option value="surface">Surface</option>
  <option value="line">Line</option>
  <option value="stick">Stick</option>
  <option value="sphere">Sphere</option>
</select>
<button class="btn" onclick="applyStyle()">Apply</button>
<div id="misColors"></div>
<h4>View</h4>
<button class="btn" id="btnSpin" onclick="toggleSpin()">Spin</button>
<button class="btn" onclick="zoomTo()">Auto View</button>
<h4>Tools</h4>
<button class="btn" onclick="screenshot()">Screenshot</button>
<button class="btn" onclick="resetView()">Reset</button>
</div>
<div id="info">3Dmol.js &mdash; left-drag: rotate &bull; scroll: zoom &bull; right-drag: pan</div>
<script>
var state = {{
  repType: "cartoon",
  misSeqs: {mis_data_json},
  misColors: {mis_colors_json},
  loopSeqs: {loop_data_json},
  chainId: "{chain_id}",
  spinning: false
}};
var hasMis = {has_mis};
var viewer = null;
var pdbData = {json.dumps(pdb_content)};

function initViewer() {{
  viewer = $3Dmol.createViewer(document.getElementById("viewer"), {{backgroundColor:"0x1a1a2e"}});
  viewer.addModel(pdbData, "pdb");
  redraw();
  viewer.zoomTo();
  viewer.render();
  if (hasMis) initColorPickers();
}}

function redraw() {{
  viewer.removeAllModels();
  viewer.addModel(pdbData, "pdb");
  if (hasMis) {{
    // White base for the MIS chain, then colored overlays (notebook pattern)
    viewer.setStyle({{chain:state.chainId}}, {{cartoon:{{color:"white"}}}});
    for (var i=0; i<state.misSeqs.length; i++) {{
      var s=state.misSeqs[i][0], e=state.misSeqs[i][1];
      var col=state.misColors[i%state.misColors.length];
      var res=[]; for(var r=s;r<=e;r++) res.push(r);
      viewer.addStyle({{chain:state.chainId,resi:res}}, {{cartoon:{{color:col}}}});
      viewer.addStyle({{chain:state.chainId,resi:s}}, {{cartoon:{{color:"skyblue"}}}});
      viewer.addStyle({{chain:state.chainId,resi:e}}, {{cartoon:{{color:"black"}}}});
    }}
    // Designed loops in orange
    for (var i=0; i<state.loopSeqs.length; i++) {{
      var s=state.loopSeqs[i][0], e=state.loopSeqs[i][1];
      if (s<=0 || e<=0) continue;
      var res=[]; for(var r=s;r<=e;r++) res.push(r);
      viewer.addStyle({{chain:state.chainId,resi:res}}, {{cartoon:{{color:"orange"}}}});
    }}
  }} else {{
    viewer.setStyle({{}}, {{cartoon:{{}}}});
  }}
  viewer.render();
}}

function initColorPickers() {{
  var h='<h4>MIS Segments</h4>';
  for(var i=0;i<state.misSeqs.length;i++){{
    var r=state.misSeqs[i][0]+'-'+state.misSeqs[i][1];
    var c=state.misColors[i%state.misColors.length];
    h+='<div style="display:flex;align-items:center;margin:3px 0">'+
      '<input type="color" value="'+c+'" data-idx="'+i+
      '" onchange="colorChange(this)" style="width:28px;height:18px;border:none;border-radius:2px;cursor:pointer;background:none;margin-right:6px">'+
      '<span style="font-size:12px">'+r+'</span></div>';
  }}
  document.getElementById("misColors").innerHTML=h;
}}

function colorChange(el) {{
  state.misColors[parseInt(el.dataset.idx)]=el.value;
  redraw();
}}

function applyStyle() {{
  state.repType=document.getElementById("sRep").value;
  var map={{cartoon:"cartoon",surface:"surface",line:"line",stick:"stick",sphere:"sphere"}};
  var rep=map[state.repType]||"cartoon";
  function addRep(sel,color){{var o={{}};o[rep]={{color:color}};viewer.addStyle(sel,o);}}
  viewer.removeAllModels();
  viewer.addModel(pdbData,"pdb");
  if(hasMis){{
    addRep({{chain:state.chainId}},"white");
    for(var i=0;i<state.misSeqs.length;i++){{
      var s=state.misSeqs[i][0],e=state.misSeqs[i][1];
      var res=[];for(var r=s;r<=e;r++)res.push(r);
      addRep({{chain:state.chainId,resi:res}},state.misColors[i%state.misColors.length]);
      addRep({{chain:state.chainId,resi:s}},"skyblue");
      addRep({{chain:state.chainId,resi:e}},"black");
    }}
    // Designed loops in orange
    for(var i=0;i<state.loopSeqs.length;i++){{
      var s=state.loopSeqs[i][0],e=state.loopSeqs[i][1];
      if(s<=0||e<=0)continue;
      var res=[];for(var r=s;r<=e;r++)res.push(r);
      addRep({{chain:state.chainId,resi:res}},"orange");
    }}
  }}else{{
    addRep({{}},"spectrum");
  }}
  viewer.render();
}}

function toggleSpin() {{state.spinning=!state.spinning;viewer.spin(state.spinning);document.getElementById("btnSpin").textContent=state.spinning?"Spin ON":"Spin";}}
function zoomTo() {{viewer.zoomTo();viewer.render();}}
function screenshot() {{viewer.jpegUri(function(u){{var a=document.createElement("a");a.href=u;a.download="mis_viewer.jpg";document.body.appendChild(a);a.click();document.body.removeChild(a);}});}}
function resetView() {{
  state.spinning=false;viewer.spin(false);
  document.getElementById("btnSpin").textContent="Spin";
  document.getElementById("sRep").value="cartoon";
  state.misColors={mis_colors_json};
  redraw();viewer.zoomTo();
  if(hasMis)initColorPickers();
}}

if(document.readyState==="loading") document.addEventListener("DOMContentLoaded",initViewer);
else initViewer();
</script>
</body>
</html>"""
    return html


def build_simple_pdb_viewer(
    pdb_content: str,
    chain_id: str = "A",
    color_scheme: str = "spectrum",
) -> str:
    """Build a simple NGL Viewer for a PDB structure with full controls."""
    return build_ngl_viewer_html(
        pdb_content=pdb_content,
        chain_id=chain_id,
        title=f"PDB Viewer - {chain_id}",
    )


def save_viewer_html(
    output_path: Path,
    pdb_content: str,
    chain_id: str,
    sequences: list[tuple[int, int]],
    distances: Optional[list[dict]] = None,
    **kwargs,
) -> Path:
    """Save NGL Viewer HTML to a file."""
    colors = [
        "red", "lime", "blue", "yellow", "magenta", "cyan",
        "orange", "purple", "pink", "brown",
    ]
    html = build_ngl_viewer_html(
        pdb_content=pdb_content,
        chain_id=chain_id,
        mis_sequences=sequences,
        mis_colors=colors,
        title=f"MIS Viewer - {chain_id}",
    )
    output_path.write_text(html, encoding="utf-8")
    return output_path
