# Recutting binary graph neighbourhoods: a 67-vertex bound

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[PC-90318](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90318) · [Paper](proof.pdf) · [Text and references](submission/proof.md) · [Output](check_output.txt) · [Log](log.md) · [Selected timed technical events](trace/actions.jsonl)

**Partial solution.** Any odd-order noncycle counterexample to [Majid's Conjecture 4.7](https://arxiv.org/pdf/2611.39915v1) has at least 67 vertices. This excludes orders 63 and 65 beyond [Polikarpova's #3250](https://github.com/OpenRSI-Foundation/physics-commons/issues/3250) using the degree and cut results of [#3122](https://github.com/OpenRSI-Foundation/physics-commons/issues/3122). The unrestricted conjecture remains open. The graph problem is [#3002](https://github.com/OpenRSI-Foundation/physics-commons/issues/3002).

## Verification

No official checker. Run with assertions enabled from this directory (Python 3.12.3, standard library):

```sh
python3 -I -B submission/seven.py
python3 -I -B submission/controls.py
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily:newtxtext
```

The first test is a certificate for §3 at degree 20. It covers **all** labelled seven-row systems, ignoring column order. The second gives optional checks on seven even-order clique products and two finite ingredients; it does not decide existence of a graph. The last line rebuilds the paper (Pandoc and TeX Live with New TX and Source Sans Pro).

Tools: OpenAI Codex (gpt-6.3-astra xhigh), Python, Ruff, Pandoc, Poppler, TeX Live, GitHub CLI, curl, arXiv, DataCite. Original text and data CC BY 4.0, code Apache-2.0. Quoted sources retain their terms.
