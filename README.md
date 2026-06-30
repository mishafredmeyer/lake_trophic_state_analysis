Last edited:  June 2026

# Processes Driving Patterns of Lake Water Color across the Contiguous United States

Authors: Michael F Meyer, Isabella A Oleksy, Jill S Baron, Stephanie E Hampton, Dina M Leech, Amina I Pollard, Hilary A Dugan, Rachel M Pilla, Tyler V King, Robert Ladwig, Sapna Sharma, Jacob A Zwart, Nicholas J Gubbins, Jianning Ren, Matthew RV Ross, Simon N Topp, Jida Wang, R Iestyn Woolway

Points of Contact: Michael Meyer (mfmeyer@usgs.gov)

Repository Type: R scripts supporting publication

Year of Origin: 2026 (Original Publication)

Year of Version: 2026

Digital Object Identifier (DOI): TBD

USGS Information Product Data System (IPDS) no.: TBD

## Respository Contents 

This repository contains scripts for the associated manuscript 
"Processes Driving Patterns of Lake Water Color across the Contiguous United States".
The goal of the scripts contained within this repository is to support the main analyses 
presented in the manuscript. 

The repository is meant to contain all scripts, data, and figures
relating to the project. The authors structured the project with a few
components that they hope will allow for others to be able to work most
efficiently, but they recognize that this may not be realized. If you
have suggestions for improvements, please feel free to send them over
email to Michael (mfmeyer@usgs.gov).

The manuscript uses data from:
- [The Lake Trophic State - US Dataset](https://doi.org/10.6073/pasta/212a3172ac36e8dc6e1862f9c2522fa4)
- [The Global Lake area, Climate, and Population Dataset](https://doi.org/10.6073/pasta/e0bf4571ca6cbfb81c3ed7caefc85fc6)
- [HydroLAKES](https://doi.org/10.1038/ncomms13603) 
- [HydroBASINS](https://doi.org/10.1002/hyp.9740)
- [The National Atmospheric Deposition Program](https://nadp.slh.wisc.edu/maps-data/ntn-gradient-maps/)
- [The National Land Cover Database](https://www.usgs.gov/centers/eros/science/national-land-cover-database)
- [The Nonindigenous Aquatic Species Database](https://nas.er.usgs.gov/queries/statesearch.aspx)

The directories for this analysis need to be structured according to the tree:
```
├───Data
├───Figures
└───Scripts
```
where data are read from and written to `Data`. 

The ultimate goal of the analysis is to ask:
1. How are lake trophic states distributed nationally,
2. How has lake trophic state prevalence changed over time,
3. What are the main basin characteristics for each trophic state, 
4. How do lake trophic states co-occur with human populations. 

## Repository Organization

- `Scripts/00_data_aggregation.R`: This script harmonizes the assortment of datasets into an analysis-ready format. 
    - `Inputs`: Pre-aggregated forms of the datasets described above. 
    - `Outputs`: A CSV of the final, analysis-ready dataset. 
- `Scripts/01_regression_tree_mapping.R`: This script takes the outputs from `00_data_aggregation.R` and performs a series of regression trees with the data. 
    - `Inputs`: The final output of `00_data_aggregation.R`.
    - `Outputs`: Several pngs that report results from the regression tree models.   
- `Scripts/02_random_forest_models.R`: This script takes the outputs from `00_data_aggregation.R` and performs a series of random forest models with the data. 
    - `Inputs`: The final output of `00_data_aggregation.R`.
    - `Outputs`: Several pngs and summary CSVs that report results from the random forest models.   
- `Scripts/03_lts_mean_trend_plotting.R`: This script takes the outputs from `00_data_aggregation.R` and plots prevalence and trend of each trophic state at the national scale. 
    - `Inputs`: The final output of `00_data_aggregation.R`.
    - `Outputs`: Several pngs of trophic state prevalence and trend at the national scale.  
- `Scripts/04_human_ts_change.R`: This script evaluates the relative abundance of human populations that might live near lakes of a given trophic state. 
    - `Inputs`: The final output of `00_data_aggregation.R` as well as aggregated human population data from the GLCP. 
    - `Ouputs`: Several pngs and CSVs of human-lake co-occurence.
- `.gitignore`: A file specifying which files should not be tracked in the git repository. 

## Setup and Package Installation

The scripts contained herein were run using R version 4.4.2.

Necessary Packages to run this codebase include:
- [tidyverse](https://cran.r-project.org/web/packages/tidyverse/index.html)
- [sf](https://cran.r-project.org/web/packages/sf/index.html)
- [biscale](https://cran.r-project.org/web/packages/biscale/index.html)
- [grid](https://cran.r-project.org/src/contrib/Archive/grid/)
- [rnaturalearth](https://cran.r-project.org/web/packages/rnaturalearth/index.html)
- [patchwork](https://cran.r-project.org/web/packages/patchwork/index.html)
- [cowplot](https://cran.r-project.org/web/packages/cowplot/index.html)
- [ggpubr](https://cran.r-project.org/web/packages/ggpubr/index.html)
- [scico](https://cran.r-project.org/web/packages/scico/index.html)
- [trend](https://cran.r-project.org/web/packages/trend/index.html)
- [ggtext](https://cran.r-project.org/web/packages/ggtext/index.html)
- [randomforest](https://cran.r-project.org/web/packages/randomforest/index.html)
- [ggparty](https://cran.r-project.org/web/packages/ggparty/index.html)
- [kneedle](https://cran.r-project.org/web/packages/kneedle/index.html)
- [broom](https://cran.r-project.org/web/packages/broom/index.html)
- [lubridate](https://cran.r-project.org/web/packages/lubridate/index.html)
- [rstatix](https://cran.r-project.org/web/packages/rstatix/index.html)


## Running the code

This code has been organized in piecemeal scripts. Providing that the end user has downloaded the data, they can be run in the order detailed above. 

## Built With

-   [R](https://www.r-project.org/about.html) - data formatting and processing

## Contributing

Please read [CONTRIBUTING.md](CONTRIBUTING.md) for details on the process for submitting pull requests to us. Please read [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md) for details on adhering by the [USGS Code of Scientific Conduct](https://www2.usgs.gov/fsp/fsp_code_of_scientific_conduct.asp).

## Code run time

All scripts can be run within ~10 minutes on high speed laptop. 

## Expertise required

This code assumes the end user is familiar with both R and limnological expertise. However, much of the domain expertise can be gleaned from the main associated manuscript. 

## Authors

- [Michael F Meyer](https://www.usgs.gov/staff-profiles/michael-f-meyer) - U.S. Geological Survey
- [Isabella A Oleksy](https://www.colorado.edu/ebio/isabella-oleksy) - University of Colorado - Boulder
- [Jill S Baron](https://www.nrel.colostate.edu/investigator/jill-baron-homepage/) - Colorado State University
- [Stephanie E Hampton](https://tahoe.ucdavis.edu/people/stephanie-hampton) - Tahoe Environmental Research Center
- [Dina M Leech](https://www.longwood.edu/directory/profile/leechdmlongwoodedu/) - Longwood University
- Amina I Pollard - U.S. Environmental Protection Agency
- [Hilary A Dugan](https://integrativebiology.wisc.edu/staff/dugan-hilary/) - University of Wisconsin-Madison
- [Rachel M Pilla](https://www.ornl.gov/staff-profile/rachel-m-pilla) - Oak Ridge National Laboratory
- [Tyler V King](https://www.usgs.gov/staff-profiles/tyler-king) - U.S. Geological Survey
- [Robert Ladwig](https://www.au.dk/en/rladwig@ecos.au.dk?__cf_chl_f_tk=wWDH.V9QpiP1TND3_MlafHC1w48Gftdv5WBvndD7k8I-1782858494-1.0.1.1-8l1W2Gj6c1NQg434KJ6YJgjkTgQtrtdDS2QsTHeugi8) - Aarhus University
- [Sapna Sharma](https://sharmalab.wordpress.com/people/) - York University
- [Jacob A Zwart](https://www.usgs.gov/staff-profiles/jacob-zwart) - U.S. Geological Survey
- [Nicholas J Gubbins](https://github.com/ecogub) - Colorado State University
- [Jianning Ren](https://sg.linkedin.com/in/jianning-ren-78347162) - National University of Singapore
- [Matthew RV Ross](https://github.com/matthewross07) - Colorado State University
- [Simon N Topp](https://www.upstream.tech/about/simon-topp/) - Upstream Tech
- [Jida Wang](https://ggis.illinois.edu/directory/profile/jidaw) - University of Illinois Urbana-Champaign
- [R Iestyn Woolway](https://research.bangor.ac.uk/en/persons/iestyn-woolway/) - Bangor University

## License

This project is licensed under the Creative Commons CC0 1.0 Universal License - see the [LICENSE.md](LICENSE.md) file for details.

## Suggested Citation

In the spirit of open source, please cite any re-use of the source code stored in this repository. Below is the suggested citation:

Meyer, MF and others. 2026. Processes Driving Patterns of Lake Water Color across the Contiguous United States. U.S. Geological Survey software release. Reston, VA. TBD.

Disclaimer
==========

This software has been approved for release by the U.S. Geological Survey
(USGS). Although the software has been subjected to rigorous review, the USGS
reserves the right to update the software as needed pursuant to further analysis
and review. No warranty, expressed or implied, is made by the USGS or the U.S.
Government as to the functionality of the software and related material nor
shall the fact of release constitute any such warranty. Furthermore, the
software is released on condition that neither the USGS nor the U.S. Government
shall be held liable for any damages resulting from its authorized or
unauthorized use.
