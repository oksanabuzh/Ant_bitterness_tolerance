# Invasive ants have high bitterness tolerance

## Code abd data for 
## Wagner et al. (2027) Invasive ants have high bitterness  tolerance
#### (title is subject to change) 



## Part 1: Laboratory study
in preparation

## Part 2: Field study

### Experimental design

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

## Data Files
### All data required to reproduce the analyses of this study will be awailable available open access upon publication of the associated manuscript.

#### Raw Data (`data-raw/`)
Contains raw data used in this study.
See [data_raw/README.md](data-raw) for details.

#### Processed Data (`data/`)
Contains data prepared and used in this study.
See [data/README.md](data) for details.



### R scripts (`R/`)

The project contains several R scripts that process and analyze the data:

`Field_Experiment_Analysis.R`contains the code for data analysis from the field experimnt:
- Data preparation and transformation.
- Exploratory data analysis.
- Statistical modelling.
- Model diagnostics.
- Post-hoc comparisons.
- Visualization of results.


### Results (`results/`)
Contains output tables and figures from analyses:
- Model results summaries
- Statistical test results
- Generated figures

See [results/README.md](results) for details.

## Citation

If you use the data or code from this repository, please cite the associated publication:

[Authors]. [Year]. [Manuscript title]. [Journal]. [DOI].

## Data and code availability

This repository accompanies the associated scientific publication and provides the data and analytical code required to reproduce the reported statistical analyses.
On paper acceptance the final repository will be submitted into Zenodo repository with a doi link.

## License

[Specify the license for the data and analytical code.]

## Contact

For questions regarding the code and statistical analyses, please contact:
Oksana Buzhdygan, oksana.buzh@fu-berlin.de

