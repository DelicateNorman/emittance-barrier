# Does a main bend have a universal shape?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers, 50% each including equal supervision and computing resources.

[25-page note](proof.pdf) · [Source](proof.md) · [Checks and limitations](log.md) · [Selected development records](development.jsonl)

The open question asks whether every leading optimal design minimizing the amount of reverse bending to reach the uniform TME benchmark selects the same main field: one interval at the full peak, followed by a strictly decreasing taper. Compare fields in cumulative positive angle. The class is the drift radiation-integral model in Section 2 with full horizontal phase below π; it does not impose a fixed phase margin.

- Sections 4–12: limiting variational problem, attainment, stationarity and equivalence to the question.
- Sections 13–17: next coefficient of the reverse-angle cost and selection in the reverse field.
- Sections 18–20: signs near the exit, two numerical searches, verified witnesses.
- Sections 21–24: integer and real-ball certificates of a separate positive-bend barrier. Section 25 gives sources.

## Reproduction

Use Python 3.12.3, with assertions enabled. From the repository root:

~~~sh
python3 -B check.py
python3 -B audit.py
python3 -B barrier.py
python3 -B cross.py
OPENBLAS_NUM_THREADS=1 python3 -B fit.py
OPENBLAS_NUM_THREADS=1 python3 -B stationary.py
~~~

[check.py](check.py) and [audit.py](audit.py) check exact rational examples by direct integration and backward accumulation with degree-four quadrature. [barrier.py](barrier.py) checks 197,600 tangent bounds in integers (minimum margin in units of 1e-8: 580121). These three use the standard library. [cross.py](cross.py) uses python-flint 0.9.0 for 125,400 real-ball checks on a different mesh (margin above 0.00489).

[fit.py](fit.py) and [stationary.py](stationary.py) use NumPy 2.5.5 and SciPy 1.18.1. These last two are exploratory; their agreement near 0.249145 is not an enclosure or evidence of uniqueness by itself. The accompanying theorems need expert review. The code cannot decide global selection.

PDF: Pandoc with pdflatex, 12 pt newtxtext, A4, 1.15 inch margins and [layout.tex](layout.tex). OpenAI Codex (gpt-6.3-astra xhigh) assisted with literature, mathematical analysis, programming, verification and writing.

Original text and data [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); code [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
