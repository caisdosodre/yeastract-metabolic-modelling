# Transcription factor metabolic modelling in _Saccharomyces cerevisiae_

This Python workflow integrates quantitative transcriptional regulation data from YEASTRACT+ with the Yeast9 genome-scale metabolic model to investigate the effects of transcription factor deletion and overexpression on metabolic fluxes.

Originally developed as part of my MSc dissertation, the pipeline uses bioethanol production in _Saccharomyces cerevisiae_ as a case study to demonstrate how computational modelling can help prioritise genetic interventions for experimental validation. This repository adapts the original workflow to the publicly available YEASTRACT+ dataset.

## Getting started

**Requirements:** Python 3.12 and the two input files below.

From the repository root, create a virtual environment and install the dependencies:

```bash
python -m venv .venv
source .venv/bin/activate     # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
```

**Note:** this project is made to run on Python 3.12 with the requirements stated in `requirements.txt` - note that using environments such as Colab Notebooks might require further adjustments in order to the project run properly.

Download the following files from their original sources and place them in `data/`.

| File                                                                     | Source                                                                                                                                                |
| ------------------------------------------------------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------- |
| `yeast902GEM.xml`                                                        | [Yeast-GEM v9.0.2 SBML](https://raw.githubusercontent.com/SysBioChalmers/yeast-GEM/v9.0.2/model/yeast-GEM.xml) (save as the indicated local filename) |
| `Yeastract-Regulations-Saccharomyces_cerevisiae_S288c-2026-10-28.tsv.gz` | [YEASTRACT+ downloads](https://yeastract.com/download.php), _S. cerevisiae_ S288c, 28 October 2026                                                    |

The notebook checks both SHA-256 digests against [the input configuration](config/public_input.json) to check the integrity of the input files, therefore only use the aforementioned original compressed TSV file.

Start JupyterLab and open [`yeast_metabolic_modelling.ipynb`](yeast_metabolic_modelling.ipynb):

```bash
python -m jupyter lab
```

Run the notebook from top to bottom. In the exploration parameters, choose a TF, perturbation type and environmental group/subgroup, or retain all available values. Set `GROUP = None` to run all condition pairs independently in grouped mode, or `GROUPING = "ungrouped"` to pool the observations.

## Workflow

1. Select model genes with pair-level binding and expression evidence (BE) from quantitative KO/OE records.
2. Aggregate repeated TF–target–intervention observations and normalize Log2FC relative to each TF and intervention within the selected condition.
3. Calculate the expression multiplier `p = 2**normalized_lfc` and adjust bounds of eligible single-gene GPR reactions relative to the nonzero wild-type (WT) flux.
4. Run parsimonious flux balance analysis (pFBA) and compare the ethanol exchange flux (`r_1761`) with that of the corresponding WT.

Note that Yeast9's primary objective is biomass maximization (`r_2111`).

## Results and limitations

The notebook retains all attempted scenarios in `scenarios`, including solver status, ethanol and biomass fluxes, and the secondary pFBA objective. The `runs` objects retain reaction-level fluxes, bounds and expression multipliers. When checking a solved scenario, you may explore active network paths.

Summary of the results for a run using Yeast9 v9.0.2, the configured medium and GLPK with a 20 s timeout:

| Metric                               | Pooled (A/B) | Grouped |
| ------------------------------------ | -----------: | ------: |
| Condition pairs                      |            1 |      26 |
| Aggregated expression records        |        4,416 |   7,561 |
| Attempted scenarios                  |          160 |     234 |
| Optimal                              |          110 |     161 |
| Infeasible                           |           50 |      72 |
| Time-limit optimization error        |            0 |       1 |
| Strict ethanol flux improvements     |           25 |      80 |
| Ethanol flux improvements above 1e-6 |           10 |      22 |
| Single-gene bound change occurrences |        1,157 |   2,199 |

Both analysis modes use the same reference medium and the bound logic is limited to single-gene GPR rules.

## References

- Coutinho et al. (2026), [YEASTRACT+: the 2026 update with focus on global quantitative transcription regulation data and metabolic engineering applications](https://doi.org/10.1093/nar/gkag1121).

## Licensing

No open-source license is provided for the original project code at this stage; this repository and its respective content is provided for reference purposes only. The source export and SBML model are not redistributed.

### YEASTRACT+

Source: [YEASTRACT+ regulation flat files](https://yeastract.com/download.php), _Saccharomyces cerevisiae_ S288c, 28 October 2026.

The [YEASTRACT+ Terms of Usage](https://yeastract-plus.org/termsusage.php) preserve the rights and restrictions of the original data owners and specify attribution of the resource. The export should be obtained from YEASTRACT+. A limited number of publicly available identifiers and values appear in `config/orientation_review_rules.json` solely to identify reviewed records; the associated primary sources are cited in the rules. Such fields remain subject to the original owners' terms and are not licensed as this project's original code.

### Yeast-GEM

Source: SysBioChalmers/yeast-GEM, version [v9.0.2](https://doi.org/10.5281/zenodo.14210050), 23 November 2024. The upstream model is distributed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/); see the [versioned upstream license](https://github.com/SysBioChalmers/yeast-GEM/blob/v9.0.2/LICENSE.md).

Credit: Zhang et al. (2024), _Yeast9: a consensus genome-scale metabolic model for S. cerevisiae curated by the community_, Molecular Systems Biology, [doi:10.1038/s44320-024-00060-7](https://doi.org/10.1038/s44320-024-00060-7).
