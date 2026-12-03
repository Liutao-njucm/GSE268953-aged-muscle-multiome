# -*- coding: utf-8 -*-
"""
25_model_rev3.py — Fig. 5d working model, Reviewer-3 revision (v3, 2026-12-03)

v3 changes (R2 language rule + R3 Major 3 "moderate the causal interpretation"):
  - box 1: "donors 60–77 vs 20–27 y" -> "19–27 y" (age-range correction)
  - box 3: "LOSS OF CLOCK LICENCE" -> "CLOCK REPRESSOR OUTPUT REDUCED";
           "occupy the enhancers" -> "motifs enriched at open enhancers"
           (we have motif enrichment + chromVAR deviation, no occupancy data)
  - box 4: ">90% still primed (OR 1.85–2.55)" -> "90.4% chromatin-primed (OR 2.17)"
           (single-threshold numbers)
  - figure title: causal "loss of clock licence opens..." ->
    correlative framing with explicit caveat
Run from the project root.
"""
import os
import re

SRC = r"D:\workbuddy\outputs\2026-10-25-20-23-31\scripts\136_redraw_fig5d.py"
dst = r"D:\workbuddy\outputs\2026-10-25-20-23-31\scripts_rev2\25_redraw_fig5d_v3.py"

s = open(SRC, encoding="utf-8").read()
s = s.replace("donors 60\\u201377 vs 20\\u201327 y", "donors 60\\u201377 vs 19\\u201327 y")
s = s.replace("LOSS OF CLOCK LICENCE", "CLOCK REPRESSOR OUTPUT REDUCED")
s = s.replace('("n", "occupy the enhancers")',
              '("n", "motifs enriched at open enhancers")')
s = s.replace(">90% still primed (OR 1.85\\u20132.55)",
              "90.4% chromatin-primed (Fisher OR 2.17)")
s = s.replace("Working model: loss of clock licence opens senescence enhancers in aged FAPs",
              "Working model (correlative; causal steps not functionally validated): "
              "clock repressor decline is associated with senescence-enhancer opening in aged FAPs")
# docstring note
s = s.replace("136_redraw_fig5d.py — Fig. 5d 工作模型面板重绘（v2, 2026-11-06）",
              "25_redraw_fig5d_v3.py — Fig. 5d v3（Reviewer 3：软化因果措辞 + 年龄/数字修正）")
open(dst, "w", encoding="utf-8").write(s)
print("written", dst)

# execute the generated script
exec(compile(open(dst, encoding="utf-8").read(), dst, "exec"))
