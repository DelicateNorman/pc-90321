# PC-90321 | No three-qubit Bell transitivity with three binary settings per side

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3036) · [Paper](proof.pdf) · [Proof and references](submission/proof.md) · [Diagnostics](check_output.txt) · [Work log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each) for supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, independent checks, code and writing.

**Partial solution.** Every three-qubit state has at least one marginal local for every three-setting binary experiment. The key is the sufficient condition $\|T\|_F^2\le1$ in §§7–8 for the full two-qubit 3322 polytope. The restriction matters: we leave the yes/no question with arbitrary finite POVMs open.

Sections 2–6 remove the completion quantifier for the existence question, treat stability and give an explicit additive approximation hierarchy. The optimizing pure state may have different marginals from the starting mixed state. The grid size is a theoretical guarantee; a zero at a fixed resolution does not certify unrestricted locality.

## Reproduction

Use Python 3.12.3 with NumPy 2.5.5. The proposal's [pinned script](https://github.com/QingyunQian/OpenProblemHunter/blob/439520ec2ebf7bb07d8052cdbc7f79704f131855/proposals/three-qubit-bell-nonlocality-transitivity/verify.py) uses the standard library. To rebuild the PDF use Pandoc and TeX Live with newtx and sourcesanspro.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -IB submission/check.py
python3 -IB /path/to/verify.py
python3 -IB /path/to/verify.py --check-json submission/candidate.json
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

This problem is for expert review. The [candidate](submission/candidate.json) is a **two-edge** example; add `--write` to regenerate it. The [proposal output](certificate_output.txt) checks compatibility and reports CHSH quantities. Our [separate diagnostics](submission/check.py) verify the two gaps by rational arithmetic. They test identities in the general proof, not exhaustive sampling of states. Completeness of the three facet classes uses [7,8] in the paper.

[Selected events](trace/actions.jsonl) include technical drafts, UTC timestamps, edited search descriptions, excerpts of outputs, failed and successful checks. Empty output means no retained text. Private information and unrelated work are omitted. Use the paper in place of drafts.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
