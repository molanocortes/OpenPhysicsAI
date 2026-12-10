#!/usr/bin/env python3
"""A scripted stand-in for an AI agent, for testing Agent mode without a model.

Agent mode launches whatever command the user chose, with the question in $OPENPHYSICS_PROMPT and an MCP configuration in
$OPENPHYSICS_MCP_CONFIG that points at the window's own engine. This script is such a command: it reads the configuration,
starts the MCP server the way a real client would, and does what a competent agent would do with the question "build
the calibration cantilever and tell me the tip deflection", printing one line per step as an agent's transcript.

It holds no key and calls no model. It exists so tools/agentwalk.nav can prove, repeatably and in seconds, that a
question typed into Agent mode reaches a result in the window with no button pressed. The real client is verified
separately (see the wave report); this is the scripted client standing in for it, and it says so in its first line.

Run by Agent mode, e.g. with the command line:  python3 tools/agent_standin.py
"""
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))
from openphysicsai import Client, JobFailed  # noqa: E402  (the repository's Python client, docs/python.md)


def say(text):
    print(text, flush=True)


def main():
    prompt = os.environ.get("OPENPHYSICS_PROMPT", "")
    cfg_path = os.environ.get("OPENPHYSICS_MCP_CONFIG", "")
    say("(scripted stand-in agent: no model is called; this proves the window's side of Agent mode)")
    if not cfg_path or not Path(cfg_path).exists():
        say("no MCP configuration was passed: Agent mode did not set $OPENPHYSICS_MCP_CONFIG")
        return 2
    server = json.loads(Path(cfg_path).read_text())["mcpServers"]["openphysics"]
    mcp = Client.command([server["command"]] + server.get("args", []), stderr=subprocess.DEVNULL, timeout=120,
                         client_name="agent-standin", client_version="1")
    say(f"I was asked: {prompt.splitlines()[0] if prompt else '(nothing)'}")
    stl = str(ROOT / "samples" / "cantilever.stl")
    steps = [
        ("project_create", {"name": "agent-cantilever", "overwrite": True}, "I start a project for the cantilever."),
        ("geometry_import", {"path": stl, "units": "mm", "name": "cantilever"}, "I import the part, in millimetres as you said."),
        ("material_assign", {"body": "cantilever", "material": "alsi10mg_lpbf", "source": "user"},
         "I give it the library's AlSi10Mg, whose values name their sources."),
        ("mesh_generate", {"element_size": "1 mm"}, "I divide it into 1 mm cells, which is quick."),
        ("lpbf_build_run", {"body": "cantilever", "build_orientation": "Y", "layer_thickness_sim": "1 mm",
                            "inherent_strain": {"exx": -0.001, "eyy": -0.002, "ezz": 0, "provenance": "assumed",
                                                "source": "a demonstration strain, the refinement study's tensor (validation/printing-refinement), not a calibration"},
                            "material": {"youngs_modulus": "71000 MPa", "poissons_ratio": 0.33, "provenance": "user"},
                            "cut": {"height": "2.5 mm", "kerf": "0.3 mm", "from_x": "10 mm", "provenance": "assumed"},
                            "label": "agent stand-in"}, "I start the build, layer by layer, with the sample's assumed cut."),
    ]
    job = None
    for name, args, words in steps:
        say(words)
        r = mcp.call(name, args, raise_error=False)
        if not r.ok:
            say(f"that was refused: {json.dumps(r.structured)[:300]}")
            return 1
        value = r.value if isinstance(r.value, dict) else {}
        job = value.get("job_id", job)
    say("I wait for the build to finish.")
    try:
        value = mcp.job_wait(job, poll_s=20)
    except JobFailed as e:
        value = e.status
    if value.get("state") != "succeeded":
        say(f"the build did not finish: {value.get('state')}")
        return 1
    res = (value.get("summary") or {}).get("results", {})
    say(f"The tip rises {res.get('tip_uz_after_cut_mm', float('nan')):.3f} mm once the part is cut off the plate "
        f"({res.get('tip_uz_before_cut_mm', float('nan')):.3f} mm while it is still on it).")
    mcp.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
