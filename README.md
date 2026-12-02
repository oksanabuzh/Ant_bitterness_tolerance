# Invasive ants have high bitterness tolerance

# Code abd data for 
# Wagner et al. (2027) Invasive ants have high bitterness  tolerance
### (title is subject to change) 


# Part 1: Laboratory study


# Part 2: Field study

## Experimental design

We conducted a dual-choice field experiment with 10 ant species in Catalonia, Spain, in 2025.

The experimental design comprised:

- 10 ant species.
- 10 replicates per species.
- Two feeder pairs per replicate.
- Three repeated observations per feeder pair at 30, 60, and 90 min after feeder deployment.
- 600 feeder-pair observations in total.

Each replicate contained two feeder pairs:

| Feeder pair | Control solution | Treatment solution |
|---|---|---|
| Control vs LQ | 1 M sucrose | 1 M sucrose + 0.156 mM quinine |
| Control vs HQ | 1 M sucrose | 1 M sucrose + 0.625 mM quinine |

We recorded the number of ants feeding on each solution at each observation time.

## Studied species

| Species | Ecological group |
|---|---|
| *Lasius neglectus* | Invasive species |
| *Linepithema humile* | Invasive species |
| *Tapinoma darioi* | Invasive species |
| *Crematogaster scutellaris* | Pest species |
| *Lasius grandis* | Pest species |
| *Aphaenogaster senilis* | Key species |
| *Camponotus cruentatus* | Key species |
| *Messor barbarus* | Key species |
| *Pheidole pallidula* | Key species |
| *Tetramorium caespitum* | Key species |

## Repository structure

```text
repository/
├── README.md
├── data/
│   ├── Bittering agent acceptance_TFG.csv
│   ├── ...
│   └── Species_traits.csv
├── R/
│   ├── ...
│   └── Field_Experiment_Analysis.R
├── figures/
├── results/
└── LICENSE
```

### Data files

| File | Description |
|---|---|
| `Bittering agent acceptance_TFG.csv` | Original experimental data containing observations of ant feeding abundance. |
| `Species_traits.csv` | Ecological classifications of the studied ant species. |
| `Field_Predicted_probabilities.csv` | Species-specific feeding probabilities and their standard errors estimated using the binomial GLMM. |
| `Metadata.csv` | Description of dataset variables, units, identifiers, and experimental treatments. |

### R scripts

`Field_Experiment_Analysis.R`contains the code for:
- Data preparation and transformation.
- Exploratory data analysis.
- Statistical modelling.
- Model diagnostics.
- Post-hoc comparisons.
- Visualization of results.



## Citation

If you use the data or code from this repository, please cite the associated publication:

[Authors]. [Year]. [Manuscript title]. [Journal]. [DOI].

## Data and code availability

This repository accompanies the associated scientific publication and provides the data and analytical code required to reproduce the reported statistical analyses.

## License

[Specify the license for the data and analytical code.]

## Contact

For questions regarding the statistical analyses, please contact:

[Oksana Buzhdygan]

[Freie Universität Berlin]

[oksana.buzh@fu-berlin.de ]

