<div align="center">

# Rare Disease, Real Kid

**Which existing drugs could help a child with mosaic variegated aneuploidy?**

[Eunchan Hwang](https://eunchan.dev), Duke University · MVA Hackathon 2026, Track 2

<a href="reports/track2-mechanism-and-repurposing.md"><img alt="Report: Full analysis" src="https://img.shields.io/badge/Report-Full%20analysis-0B4F8A?style=flat-square"></a>
<a href="https://sagebio-rare-disease-real-kid-mva-hackathon-2026.hf.space/"><img alt="Hackathon: Sage Bionetworks" src="https://img.shields.io/badge/Hackathon-Sage%20Bionetworks-555555?style=flat-square"></a>
<a href="https://github.com/danielh325/EVA_MVA2026/releases/tag/v1.0.0"><img alt="Code: v1.0.0" src="https://img.shields.io/badge/Code-v1.0.0-2E7D32?style=flat-square"></a>
<a href="LICENSE"><img alt="License: CC BY 4.0" src="https://img.shields.io/badge/License-CC%20BY%204.0-6A1B9A?style=flat-square"></a>

<img src="reports/figures/t2-cetsa-bubr1.png" alt="Bar chart of BubR1 thermal stability for four compounds: TG-101209 2.19 times control and BAY 1816032 1.33 times are stabilised; compound 8i 0.65 times and compound 8h 0.29 times are destabilised" width="80%">

</div>

**In short:** two changes in the gene *BUB1B* leave one child with too little of a protein called BubR1, so their cells can end up with the wrong number of chromosomes. No approved drug clearly raises BubR1. But two lab compounds **do stabilize it in living cells**, and the usual way of searching drug databases misses them.

These are ideas to test, not medical advice. Nothing here has been tried in anyone with this disease.

**Built with** Python · ChEMBL · PrimeKG · OptimusKG · TxGNN · AlphaFold

> **Credit:** the diagnosis came from team `texdata`. Their Track 1 entry matched the clinical answer exactly (100/100), and this Track 2 work starts from it.

## What is released

- [x] Full report with figures, references and a 3D structure viewer (`reports/track2-structure-viewer.html`)
- [x] 25 analysis scripts, with their saved outputs
- [ ] Track 1 code (belongs to team `texdata`)
- [ ] Patient sequence data (private, and deleted under the hackathon's terms)

## Results

- **Two compounds stabilize BubR1 in cells:** TG-101209 (2.19×) and BAY 1816032 (1.33×). They sit in a test titled *"Destabilization of BUB1B"*, so a search that reads only titles gets them backwards.
- **Drug data leans toward switching proteins off.** In ChEMBL, descriptions that start with "Inhibition of" outnumber "Activation of" by **42 to 1**. That hurts every disease caused by too little of a protein.
- **53% of 1,018 disease genes** have no drug target in ChEMBL at all.

| Idea | Status | Main doubt |
|---|---|---|
| **Metformin**, to ease the strain that extra chromosomes put on cells | Approved | Shown in trisomy-21 cells, never in this disease |
| **Sodium phenylbutyrate**, to help the protein fold | Approved | Its folding effect is disputed |
| **Arimoclomol**, to boost the cell's folding helpers | Approved | May act in the wrong part of the cell |
| **NAD⁺ precursors**, to keep BubR1 stable | Not an approved drug | Could also support tumours |
| **A new drug built on the two stabilizers** | Does not exist yet | Tested only on the normal protein |

The [report](reports/track2-mechanism-and-repurposing.md) scores all the candidates, lists drugs to avoid, and plans 11 experiments that could prove each idea right or wrong.

## Method

1. **Read each record, not the title.** Check the direction of every measurement on BubR1 in ChEMBL.
2. **Search two knowledge graphs** (PrimeKG and OptimusKG) for drugs that reach the disease genes, and rank them with TxGNN.
3. **Judge each idea by mechanism**, and drop drugs that would weaken cell division further.
4. **Try to break the results.** An automatic version of step 1 failed its own test on held-out data, and two stability predictors failed their controls. The report says so.

## Getting started

This check needs only Python and takes about 20 seconds. It prints the BubR1 result above from the live database.

```bash
git clone https://github.com/danielh325/EVA_MVA2026.git
cd EVA_MVA2026
python3 mva/track2/14_bub1b_cetsa_audit.py
```

Scripts 01–07 also need TxGNN, PrimeKG or OptimusKG. Versions are in [`requirements.txt`](mva/track2/requirements.txt).

## Data

No patient sequence data is in this repository. The report does include details that came from it, such as the two variants and some medical history, published as the hackathon's terms allow.

## Project structure

```
reports/        the report, its figures and the structure viewer
mva/track2/     numbered analysis scripts, each next to its saved output
mva/results/    earlier copy of the report
```

## Limitations

- One of the child's two variants (`p.Asn1002Lys`) has never been tested in a lab. The case for it rests on similar variants.
- The stabilizing effect was measured on the normal protein, and both compounds are too toxic to use as treatment.

## AI use

Claude wrote and ran the analysis and drafted the report. Direction, scope and judgement were the author's. [Section 10 of the report](reports/track2-mechanism-and-repurposing.md#10-methods-software-and-ai-disclosure) lists every model used.

## Citation

```bibtex
@software{hwang2026mva,
  author  = {Hwang, Eunchan},
  title   = {Rare Disease, Real Kid: Ranking Drugs to Repurpose for Mosaic Variegated Aneuploidy},
  year    = {2026},
  version = {1.0.0},
  url     = {https://github.com/danielh325/EVA_MVA2026}
}
```

Thank you to the child and family who chose to share a genome with strangers, and to team `texdata`, the MVA Society, Sage Bionetworks, Hugging Face and BEACON.

## License

[CC BY 4.0](LICENSE) for the code and reports. AlphaMissense scores are used under CC BY-NC-SA 4.0. The other databases and models keep their own licenses.

---

<div align="center">

Questions or bugs? [Open an issue](https://github.com/danielh325/EVA_MVA2026/issues). If this helped you, a star helps others find it.

**[Eunchan Hwang](https://eunchan.dev)** · BME + CS at Duke<br>
[GitHub](https://github.com/danielh325) · [LinkedIn](https://www.linkedin.com/in/eunchan-hwang) · [Google Scholar](https://scholar.google.com/citations?user=YrZVmdQAAAAJ) · [Email](mailto:eunchan.hwang@duke.edu)

</div>
