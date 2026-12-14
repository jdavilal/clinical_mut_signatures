---
title: "Updated Foundation Signature Analysis"
author: "Jaime Davila/Zach Fogarty"
date: "2026-12-10"
output:
  html_document:
    keep_md: yes  
editor_options:
  chunk_output_type: console
---




``` r
library(Hmisc)
library(data.table)
library(lsa)
library(kableExtra)
library(plyr)
library(tidyverse)
library(arsenal)
library(NMF)
library(MutationalPatterns)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(stringr)
library(factoextra)
library(dendsort)
library(consort)
library(broom)
```

# Introduction

We start by loading the `.Rdata` generated from the XML for 3,946 samples



``` r
#load('foundation_3946_samples.Rdata')
load("foundation.Rdata")

nstart <- length(unique(sampledf$newid))
sampledf$reportyear <- as.numeric(gsub('-.*$','',sampledf$reportdate))
```

We start by subsetting to the samples that meet the following criteria:

* We were able to find research authorization for patient
* Age is over 18
* The assay type is not `FoundationOneLiquidDx`
* The assay was performed between 2017 to 2021


``` r
## identify samples with research authorization
samplekeep <- read.table('resauth_samples.txt',header=F)

## identify sampleIDs for those w/ age >= 18
eligibleids <- sampledf$newid[sampledf$age >= 18]

## identify sampleIDs for those w/out the 'liquid dx' test type
eligibleids2 <- sampledf$newid[sampledf$TestType != 'FoundationOneLiquidDx']

## and sampleIDs for those from prior to 2022
eligibleids3 <- sampledf$newid[sampledf$reportyear!=2016 & sampledf$reportyear!= 2022]

keepids <- intersect(intersect(intersect(samplekeep$V1,eligibleids),eligibleids2),eligibleids3)

sampledf<- sampledf[sampledf$newid %in% keepids,]
```

After dropping samples with missing Tumor Mutation Burden (TMB) data or missing Microsatellite Instability (MSI) data, the number of samples is reduced to 2956.  On our second round of filtering we remove samples with missing TMB (Tumor Mutational Burden) or MSI (Microsatellite instability)



``` r
consort_sampledf <- sampledf |>
  mutate(no.tmb.status =
           is.na(tumor.mutation.burden.status) |
           is.na(MutPerMB) |
           tumor.mutation.burden.status=="unknown") |>
  mutate(no.msi.status = 
           is.na(microsatellite.instability.status) |
           microsatellite.instability.status=="unknown") |>
  mutate(high.tmb = tumor.mutation.burden.status=="high")


missings <- sampledf$newid[is.na(sampledf$tumor.mutation.burden.status) | 
                             is.na(sampledf$MutPerMB)|
                             is.na(sampledf$microsatellite.instability.status) |
                             sampledf$tumor.mutation.burden.status=='unknown'|
                             sampledf$microsatellite.instability.status=='unknown']

sampledf  <- sampledf[!(sampledf$newid %in% missings),]
```


We end up with 2498 samples. After this we condense `SubmitedDiagnosis` into an easier-to-work-with set of values, using the following functions:



``` r
add_other_diagnosis <- function (sampledf) {
  sampledf |>
    tibble()|>
    mutate(other.dx = case_match(
      str_to_lower(SubmittedDiagnosis),
      'soft tissue sarcoma (nos)' ~ 'Soft T. Sarc. NOS',
      'salivary gland carcinoma (nos)' ~ 'Sal. gland. NOS',
      .default="None"))
}
```


``` r
add_primary_tissue <- function(sampledf) {
  sampledf$primary.tissue <- 
    ifelse(grepl('breast',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'breast',
    ifelse(grepl('brain',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'brain',
    ifelse(grepl('lung',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'lung',
    ifelse(grepl('pancreas',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'pancreas',
    ifelse(grepl('ovary|ovarian',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'ovary',
    ifelse(grepl('prostate',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'prostate',
    ifelse(grepl('colon|colorectal',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'colorectal', 
    ifelse(grepl('liver', sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'liver',
    ifelse(grepl('bladder',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'bladder',
    ifelse(grepl('stomach',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'stomach',
    ifelse(grepl('uterus',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'uterus',
    ifelse(grepl('thyroid',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'thyroid',
    ifelse(grepl('lymphoma',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'lymphoma',
    ifelse(grepl('kidney',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'kidney',
    ifelse(grepl('head and neck',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'head and neck',
    ifelse(grepl('skin',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'skin',
    ifelse(grepl('esophagus',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'esophagus',
    ifelse(grepl('bone marrow',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'bone marrow',
    ifelse(grepl('cervix',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'cervix',
    ifelse(grepl('fallopian tube',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'fallopian tube',
    ifelse(grepl('salivary gland',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'salivary gland',
    ifelse(grepl('thymus',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'thymus',
    ifelse(grepl('sarcoma',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'connective t.',
    ifelse(grepl('bone sarcoma',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'bone',
    ifelse(grepl('unknown primary',sampledf$SubmittedDiagnosis,ignore.case=TRUE), 'unknown primary',       
         'other')))))))))))))))))))))))))
  sampledf
}
```

## CONSORT plot

Let's summary the previous analysis into a CONSORT-style plot for figure 1


``` r
consort_sample <-consort_sampledf |>
  select(newid, no.tmb.status, no.msi.status, high.tmb, SubmittedDiagnosis)|>
  add_other_diagnosis() |>
  add_primary_tissue() |>
  as.data.table(consort_sampledf)

consort_sample [, exc:=seqFreq('No TMB info.'  = no.tmb.status,
                               'No MSI info.'  = no.msi.status,
                                noneNA=TRUE)]

consort_sample [, qual:=is.na(exc)]
consort_sample [, high:=ifelse(high.tmb, 1, NA)]

consort_sample [, diag:=ifelse(high.tmb & 
                                 (other.dx!="None" | primary.tissue=="unknown primary") , 1, NA)]


set_consort_defaults(
  txt_gp = gpar(fontfamily = "sans", fontsize = 15, col = "black"),
  label_txt_gp = gpar(fontfamily = "sans", fontsize = 15, fontface = "bold", col = "#2C3E50")
)

p <- consort_plot(consort_sample,
             orders = c(newid   = 'Screened',
                        exc     = 'Excluded',
                        qual    = 'Clinical cohort',
                        high    = 'High TMB cohort',
                        diag    = 'Diagnostic challenges\n(CUP & NOS))'),
             side_box='exc')

plot(p)
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-8-1.png)<!-- -->

``` r
jpeg ("review.figures/fig.1.jpg", 
     width=4, height=6, units='in',
     res=300, pointsize=20)
plot(p)

dev.off()
```

```
## png 
##   2
```


## Clinical cohort summary

We will create a function to load our clinical cohort



``` r
load_clean_cohort <- function () {
  load("foundation.Rdata")

  nstart <- length(unique(sampledf$newid))
  sampledf$reportyear <- as.numeric(gsub('-.*$','',sampledf$reportdate))
  
  samplekeep <- read.table('resauth_samples.txt',header=F)
  eligibleids <- sampledf$newid[sampledf$age >= 18]
  eligibleids2 <- sampledf$newid[sampledf$TestType != 'FoundationOneLiquidDx']
  eligibleids3 <- sampledf$newid[sampledf$reportyear!=2016 & sampledf$reportyear!= 2022]

  keepids <- intersect(intersect(intersect(samplekeep$V1,eligibleids),eligibleids2),eligibleids3)

  sampledf <- sampledf[sampledf$newid %in% keepids,]
  
  missings <- sampledf$newid[is.na(sampledf$tumor.mutation.burden.status) | 
                             is.na(sampledf$MutPerMB)|
                             is.na(sampledf$microsatellite.instability.status) |
                             sampledf$tumor.mutation.burden.status=='unknown'|
                             sampledf$microsatellite.instability.status=='unknown']

  sampledf  <- sampledf[!(sampledf$newid %in% missings),]
  
  sampledf <- add_other_diagnosis(sampledf)
  add_primary_tissue(sampledf)
}

sampledf <- load_clean_cohort()
```



Let's summarize the clinical cohort (n=2,498):




``` r
mss_levels = c("MSS","MSI-L","MSI-H")

tissue_tbl <- sampledf %>%
  filter(primary.tissue!="other" & primary.tissue!="unknown primary") 
  

tissue_levels <- sort(table(droplevels(tissue_tbl)$primary.tissue), decreasing=TRUE) %>% rownames()

tissue_levels <- c(tissue_levels, "other", "unknown primary")

nsampledf <- sampledf %>%
  mutate(primary.tissue = factor(primary.tissue, levels=tissue_levels)) %>%
  mutate(microsatellite.instability.status = 
           factor(microsatellite.instability.status,
                  levels=mss_levels)) %>%
  mutate(tumor.mutation.burden.status =
           str_to_title(tumor.mutation.burden.status)) |>
  mutate(msi.status =
           if_else(microsatellite.instability.status=="MSI-H",
                   "MSI-H","MSS")) |>
  mutate(msi.status = factor(msi.status,
                             levels=c("MSS", "MSI-H")))
```



``` r
general_cohort_tbl <- tableby( ~  Gender + age + primary.tissue +
                                 tumor.mutation.burden.status+
                                 msi.status,
                       data=nsampledf, 
                       control=tableby.control(
                         test=TRUE, total=TRUE, 
                         numeric.stats=c("meansd", 
                                         "q1q3", "range")))

labels(general_cohort_tbl) <-  c(tumor.mutation.burden.status="Tumor Mutation Burden status",
                          MutPerMB="Mutations per Megabase", 
                          msi.status=
                            "Microsatellite Stability Status",
                          Gender="Sex",
                          age="Age at diagnosis, years",
                          primary.tissue="Primary site")
```



``` r
summary(general_cohort_tbl,digits=1,digits.pct=1, digits.p=3)
```



|                                    | Overall (N=2498) |
|:-----------------------------------|:----------------:|
|**Sex**                             |                  |
|&nbsp;&nbsp;&nbsp;Female            |   1388 (55.6%)   |
|&nbsp;&nbsp;&nbsp;Male              |   1110 (44.4%)   |
|**Age at diagnosis, years**         |                  |
|&nbsp;&nbsp;&nbsp;Mean (SD)         |   61.3 (13.1)    |
|&nbsp;&nbsp;&nbsp;Q1, Q3            |    54.0, 71.0    |
|&nbsp;&nbsp;&nbsp;Range             |   18.0 - 94.0    |
|**Primary site**                    |                  |
|&nbsp;&nbsp;&nbsp;lung              |   303 (12.1%)    |
|&nbsp;&nbsp;&nbsp;ovary             |    244 (9.8%)    |
|&nbsp;&nbsp;&nbsp;breast            |    219 (8.8%)    |
|&nbsp;&nbsp;&nbsp;colorectal        |    174 (7.0%)    |
|&nbsp;&nbsp;&nbsp;prostate          |    127 (5.1%)    |
|&nbsp;&nbsp;&nbsp;bladder           |    120 (4.8%)    |
|&nbsp;&nbsp;&nbsp;connective t.     |    114 (4.6%)    |
|&nbsp;&nbsp;&nbsp;liver             |    114 (4.6%)    |
|&nbsp;&nbsp;&nbsp;uterus            |    111 (4.4%)    |
|&nbsp;&nbsp;&nbsp;pancreas          |    103 (4.1%)    |
|&nbsp;&nbsp;&nbsp;thyroid           |    86 (3.4%)     |
|&nbsp;&nbsp;&nbsp;skin              |    60 (2.4%)     |
|&nbsp;&nbsp;&nbsp;lymphoma          |    51 (2.0%)     |
|&nbsp;&nbsp;&nbsp;head and neck     |    37 (1.5%)     |
|&nbsp;&nbsp;&nbsp;kidney            |    36 (1.4%)     |
|&nbsp;&nbsp;&nbsp;brain             |    35 (1.4%)     |
|&nbsp;&nbsp;&nbsp;salivary gland    |    25 (1.0%)     |
|&nbsp;&nbsp;&nbsp;stomach           |    25 (1.0%)     |
|&nbsp;&nbsp;&nbsp;esophagus         |    22 (0.9%)     |
|&nbsp;&nbsp;&nbsp;bone marrow       |    20 (0.8%)     |
|&nbsp;&nbsp;&nbsp;cervix            |    17 (0.7%)     |
|&nbsp;&nbsp;&nbsp;fallopian tube    |    16 (0.6%)     |
|&nbsp;&nbsp;&nbsp;thymus            |     7 (0.3%)     |
|&nbsp;&nbsp;&nbsp;other             |    204 (8.2%)    |
|&nbsp;&nbsp;&nbsp;unknown primary   |    228 (9.1%)    |
|**Tumor Mutation Burden status**    |                  |
|&nbsp;&nbsp;&nbsp;High              |    168 (6.7%)    |
|&nbsp;&nbsp;&nbsp;Intermediate      |   576 (23.1%)    |
|&nbsp;&nbsp;&nbsp;Low               |   1754 (70.2%)   |
|**Microsatellite Stability Status** |                  |
|&nbsp;&nbsp;&nbsp;MSS               |   2458 (98.4%)   |
|&nbsp;&nbsp;&nbsp;MSI-H             |    40 (1.6%)     |



## Characteristics of technical sequencing

Let's summmarize by test type and year


``` r
table(sampledf$TestType)
```

```
## 
##      FoundationOne  FoundationOne CDX FoundationOne Heme       HemeComplete 
##                796               1462                134                106
```

``` r
table(sampledf$TestType, sampledf$reportyear)
```

```
##                     
##                      2017 2018 2019 2020 2021
##   FoundationOne       485  311    0    0    0
##   FoundationOne CDX     0  130  602  392  338
##   FoundationOne Heme    0    1   53   32   48
##   HemeComplete         46   60    0    0    0
```

Results are from 2017 to 2021. FoundationOne and HemeComplete are exclusively from years 2017 to 2018, while CDX and Heme occur from 2019-2021

We can calculate the summmaries for mean exon depth and median coverage


``` r
sampledf$TestType <- as.factor(sampledf$TestType)
mosaic::favstats(sampledf$mean.exon.depth)
```

```
##   min     Q1 median      Q3     max     mean       sd    n missing
##  2.98 762.12 869.38 961.625 1423.31 850.4388 183.9031 2498       0
```

``` r
mosaic::favstats(sampledf$NumericCoverage)
```

```
##  min  Q1 median  Q3  max     mean       sd    n missing
##  269 748    846 942 1384 837.7599 163.1773 2461      37
```

And here is the breakdown by test type:



``` r
mosaic::favstats(NumericCoverage~TestType,
                 data=sampledf)
```

```
##             TestType min     Q1 median     Q3  max     mean       sd    n
## 1      FoundationOne 278 696.75  786.5 850.00 1048 756.5264 135.2875  796
## 2  FoundationOne CDX 269 816.00  912.5 996.00 1384 895.4294 160.8755 1430
## 3 FoundationOne Heme 318 736.00  803.0 838.00  945 774.4109 106.2042  129
## 4       HemeComplete 302 704.50  768.0 808.75  911 746.8774 103.3725  106
##   missing
## 1       0
## 2      32
## 3       5
## 4       0
```


``` r
ggplot(sampledf, aes(x=TestType,
                     y=NumericCoverage)) +
  geom_boxplot()
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-16-1.png)<!-- -->


## Associations between TMB and molecular chararacteristis

We create our High TMB cohort. Notice that we collapse primary tissues that occur in less than or equal to 3 tissues to "Other" values for primary:



``` r
get_rare_values <- function(df,var,threshold=4) {
  mytab <- table(df[,var])
  return(names(mytab)[mytab < threshold])
}

load_high_tmb_cohort <- function () {
  high_tmb <- load_clean_cohort() %>%
  tibble() %>%
  filter(tumor.mutation.burden.status=="high")
  
  combinediseasevalues <- get_rare_values(high_tmb, 'primary.tissue', 4)

  other_label <- 'other'
  high_tmb$primary.tissue[high_tmb$primary.tissue %in% combinediseasevalues] <- other_label

  return(high_tmb)
}
```


And redo our primary distribution across High TMB samples


``` r
high_tmb_df <- load_high_tmb_cohort()

high_tmb_df %>% 
  dplyr::group_by(primary.tissue) %>% 
  dplyr::summarize(n=n()) %>% 
  arrange(-n) %>%
  kbl()
```

<table>
 <thead>
  <tr>
   <th style="text-align:left;"> primary.tissue </th>
   <th style="text-align:right;"> n </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> skin </td>
   <td style="text-align:right;"> 35 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> lung </td>
   <td style="text-align:right;"> 30 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> unknown primary </td>
   <td style="text-align:right;"> 28 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> other </td>
   <td style="text-align:right;"> 20 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> bladder </td>
   <td style="text-align:right;"> 15 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> colorectal </td>
   <td style="text-align:right;"> 9 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> connective t. </td>
   <td style="text-align:right;"> 9 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> breast </td>
   <td style="text-align:right;"> 7 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> prostate </td>
   <td style="text-align:right;"> 6 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> brain </td>
   <td style="text-align:right;"> 5 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> kidney </td>
   <td style="text-align:right;"> 4 </td>
  </tr>
</tbody>
</table>



Now we are ready for Supp. table 2 from our paper by collapsing infrequent tissue types from High TMB:





|                                    | High (N=168) | Intermediate (N=576) | Low (N=1754) |
|:-----------------------------------|:------------:|:--------------------:|:------------:|
|**Mutations per Megabase**          |              |                      |              |
|&nbsp;&nbsp;&nbsp;Mean (SD)         | 46.2 (27.1)  |      9.1 (3.1)       |  2.8 (1.5)   |
|&nbsp;&nbsp;&nbsp;Q1, Q3            |  25.0, 55.5  |      6.0, 11.0       |   1.0, 4.0   |
|&nbsp;&nbsp;&nbsp;Range             | 20.0 - 170.0 |      6.0 - 19.0      |  0.0 - 5.0   |
|**Microsatellite Stability Status** |              |                      |              |
|&nbsp;&nbsp;&nbsp;MSS               | 137 (81.5%)  |     568 (98.6%)      | 1753 (99.9%) |
|&nbsp;&nbsp;&nbsp;MSI-H             |  31 (18.5%)  |       8 (1.4%)       |   1 (0.1%)   |
|**Primary site**                    |              |                      |              |
|&nbsp;&nbsp;&nbsp;skin              |  35 (20.8%)  |       8 (1.4%)       |  17 (1.0%)   |
|&nbsp;&nbsp;&nbsp;lung              |  30 (17.9%)  |     106 (18.4%)      |  167 (9.5%)  |
|&nbsp;&nbsp;&nbsp;bladder           |  15 (8.9%)   |      52 (9.0%)       |  53 (3.0%)   |
|&nbsp;&nbsp;&nbsp;colorectal        |   9 (5.4%)   |      49 (8.5%)       |  116 (6.6%)  |
|&nbsp;&nbsp;&nbsp;connective t.     |   9 (5.4%)   |      16 (2.8%)       |  89 (5.1%)   |
|&nbsp;&nbsp;&nbsp;breast            |   7 (4.2%)   |      47 (8.2%)       |  165 (9.4%)  |
|&nbsp;&nbsp;&nbsp;prostate          |   6 (3.6%)   |      14 (2.4%)       |  107 (6.1%)  |
|&nbsp;&nbsp;&nbsp;brain             |   5 (3.0%)   |       6 (1.0%)       |  24 (1.4%)   |
|&nbsp;&nbsp;&nbsp;kidney            |   4 (2.4%)   |       7 (1.2%)       |  25 (1.4%)   |
|&nbsp;&nbsp;&nbsp;other             |  20 (11.9%)  |     208 (36.1%)      | 854 (48.7%)  |
|&nbsp;&nbsp;&nbsp;unknown primary   |  28 (16.7%)  |      63 (10.9%)      |  137 (7.8%)  |


A couple of points from this analysis:

* Foundation sets their threshold for High TMB at above 20 Mut/Mb, the intermediate higher than 6 and less than 20 and Low below 6.

* Only about 7% (168/2498) of the samples are High TMB, 23% (576/2498) are intermediate, while the remaining 70% is low.

* About 1.6% (40/2498) are MSI-H. 78% (31/40) of the MSI-H are High TMB, 20% (8/40) are Intermediate, and 2% (1/40) are Low TMB.

* The top-3 most abundant primary sites for High TMB are skin, lung, bladder and constitute 48% (80/168) of the High TMb cases. These 3 tissues constitute only 28% of the Intermediate TMB and only 14% of the Low TMB cases.



## Clarifying MSI-H with low and intermediate TMB

We quickly check which samples have intermediate or low TMB and MSI-H


``` r
(discordant_msi <- sampledf |>
  filter(microsatellite.instability.status==
           "MSI-H" & MutPerMB<20) |>
  select(newid, MutPerMB,
         SubmittedDiagnosis) |>
  arrange(MutPerMB) )|>
   kbl()|>
  kable_styling()
```

<table class="table" style="margin-left: auto; margin-right: auto;">
 <thead>
  <tr>
   <th style="text-align:left;"> newid </th>
   <th style="text-align:right;"> MutPerMB </th>
   <th style="text-align:left;"> SubmittedDiagnosis </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> F01104 </td>
   <td style="text-align:right;"> 5 </td>
   <td style="text-align:left;"> Unknown primary urothelial carcinoma </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F02923 </td>
   <td style="text-align:right;"> 10 </td>
   <td style="text-align:left;"> Ovary carcinoma mixed histology </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F00937 </td>
   <td style="text-align:right;"> 13 </td>
   <td style="text-align:left;"> Liver cholangiocarcinoma </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F03517 </td>
   <td style="text-align:right;"> 14 </td>
   <td style="text-align:left;"> Bladder urothelial (transitional cell) carcinoma </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F02147 </td>
   <td style="text-align:right;"> 15 </td>
   <td style="text-align:left;"> Unknown primary carcinosarcoma </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F02617 </td>
   <td style="text-align:right;"> 15 </td>
   <td style="text-align:left;"> Prostate acinar adenocarcinoma </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F03251 </td>
   <td style="text-align:right;"> 16 </td>
   <td style="text-align:left;"> Ovary carcinosarcoma </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F02152 </td>
   <td style="text-align:right;"> 17 </td>
   <td style="text-align:left;"> Uterus carcinosarcoma </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F02972 </td>
   <td style="text-align:right;"> 19 </td>
   <td style="text-align:left;"> Ovary endometrioid adenocarcinoma </td>
  </tr>
</tbody>
</table>


``` r
discordant_msi |>
  summarize(mean.TMB=mean(MutPerMB),
            sd.TMB=sd(MutPerMB)
            )
```

```
## # A tibble: 1 × 2
##   mean.TMB sd.TMB
##      <dbl>  <dbl>
## 1     13.8   4.15
```

We collect the variants in `variant_disc_tbl` and subset them to known dMMR genes(MSH6,MSH2, PMS2, MLH1)


``` r
variant_disc_tbl <- inner_join(discordant_msi, variantdf) |>
  select(newid, MutPerMB,gene,
         cds.effect,
         functional.effect,
         protein.effect, SubmittedDiagnosis)

variant_disc_tbl |>
  filter(str_detect(gene,"MSH6|PMS|MLH1|MSH2")) |>
  select(newid, gene,protein.effect,
         SubmittedDiagnosis) 
```

```
## # A tibble: 14 × 4
##    newid  gene  protein.effect SubmittedDiagnosis                              
##    <chr>  <chr> <chr>          <chr>                                           
##  1 F01104 MSH6  Q1280*         Unknown primary urothelial carcinoma            
##  2 F01104 MSH6  Y1159*         Unknown primary urothelial carcinoma            
##  3 F02923 MSH6  S14F           Ovary carcinoma mixed histology                 
##  4 F00937 MLH1  G98S           Liver cholangiocarcinoma                        
##  5 F00937 MSH6  F1088fs*2      Liver cholangiocarcinoma                        
##  6 F03517 MLH1  R487*          Bladder urothelial (transitional cell) carcinoma
##  7 F02147 MSH6  S503C          Unknown primary carcinosarcoma                  
##  8 F02617 MSH2  L173P          Prostate acinar adenocarcinoma                  
##  9 F03251 MSH6  A921G          Ovary carcinosarcoma                            
## 10 F03251 PMS2  R211Q          Ovary carcinosarcoma                            
## 11 F03251 MSH6  G117*          Ovary carcinosarcoma                            
## 12 F03251 MSH6  D917_E919>EH*  Ovary carcinosarcoma                            
## 13 F02972 PMS2  D366H          Ovary endometrioid adenocarcinoma               
## 14 F02972 PMS2  L56V           Ovary endometrioid adenocarcinoma
```

We have 3 cases (F01104, F03517, F03251) with truncating mutations in MSH6 and one case (F03517) with mutations in MLH1



# SBS mutational signatures on high TMB samples


Let's quickly found the number of snvs per sample


``` r
nsnvs_tbl <- variantdf|>
  dplyr::count(newid) |>
  dplyr::rename(nsnvs=n)
```

And join with our cohort


``` r
sample_tbl <- sampledf |>
  inner_join(nsnvs_tbl)
```

And let's summarize number of snvs across mutational load


``` r
mosaic::favstats(nsnvs~tumor.mutation.burden.status,
                 data=sample_tbl)
```

```
##   tumor.mutation.burden.status min Q1 median Q3 max      mean        sd    n
## 1                         High  13 27     38 54 123 43.113095 20.804026  168
## 2                 Intermediate   3 10     13 16  40 13.524306  4.861143  576
## 3                          Low   1  6      8 11  60  8.657925  3.461198 1754
##   missing
## 1       0
## 2       0
## 3       0
```

``` r
sample_tbl |>
ggplot(aes(x=tumor.mutation.burden.status, 
           y=nsnvs)) +
  geom_boxplot()
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-26-1.png)<!-- -->



We start our analysis by loading the mutational context matrix for all the highly mutated samples and performing an NMF analysis using up to `k=8`:



``` r
mut_mat <- read.table("vcf.SBS96.all", header=TRUE)
rownames(mut_mat) <- mut_mat$MutationType
mut_mat$MutationType <- NULL
# Subset to samples included in our filtering criteria

final_samples <- high_tmb_df$newid
mut_mat <- mut_mat[,final_samples]
dim(mut_mat)
```

```
## [1]  96 168
```


``` r
summary(colSums(mut_mat))
```

```
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##   12.00   24.00   34.00   38.83   50.00  117.00
```




``` r
# We start the NMF analysis
estimate <- nmf(mut_mat, rank = 2:8, method = "brunet", 
                nrun = 40, seed = 123456, .opt = "v-p")
```

```
## Compute NMF rank= 2  ... + measures ... OK
## Compute NMF rank= 3  ... + measures ... OK
## Compute NMF rank= 4  ... + measures ... OK
## Compute NMF rank= 5  ... + measures ... OK
## Compute NMF rank= 6  ... + measures ... OK
## Compute NMF rank= 7  ... + measures ... OK
## Compute NMF rank= 8  ... + measures ... OK
```

And we can plot the fitness of the rank.



``` r
plot(estimate, what=c("rss"))+
   theme_minimal()+
   theme(plot.title = element_blank(),
         strip.text.x = element_blank(),
         legend.position="none",
         axis.text.y = element_text(size=15),
         axis.text.x = element_text(size=15),
         axis.title.x = element_text(size=15),
       )
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-30-1.png)<!-- -->


## Plotting atomic signatures

Notice that the elbow on the RSS plot starts around 5-6, so after some experimentation we will settle for `k=6`


``` r
nmf_res <- extract_signatures(mut_mat, rank=6, 
                              nrun=40, single_core=TRUE,seed = 123456)
```

```
## Runs: 1* 2* 3 4 5* 6 7 8 9 10* 11 12 13 14 15 16* 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 ... DONE
## System time:
##    user  system elapsed 
##   47.88    1.67   51.86
```

``` r
sig_names <- c("A","B","C","D","E","F")
colnames(nmf_res$signatures)=sig_names
rownames(nmf_res$contribution)=sig_names
plot_96_profile(nmf_res$signatures)
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-31-1.png)<!-- -->

We change the order so they can better displayed


``` r
fixed_order = c("D", "B", "E","C","F","A")
nmf_res$signatures <-  nmf_res$signatures[,fixed_order]
nmf_res$contribution <- nmf_res$contribution[fixed_order,]

colnames(nmf_res$signatures)=sig_names
rownames(nmf_res$contribution)=sig_names
plot_96_profile(nmf_res$signatures)
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-32-1.png)<!-- -->

And we can plot the similarity against the COSMIC mutational signatures:


``` r
cosmic <- as.matrix(read.table('COSMIC_v3.6_SBS_GRCh37.txt', header=TRUE)[,-1])
cos_sim_samples_signatures <- cos_sim_matrix(nmf_res$signatures, cosmic)

plot_cosine_heatmap(cos_sim_samples_signatures,
                    cluster_cols=TRUE)
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-33-1.png)<!-- -->

Now we repeat the plots using more informative names


``` r
full_names=c("TMZ","UV","dMMR","APOBEC","Tobacco","Unknown")

colnames(nmf_res$signatures)=full_names
rownames(nmf_res$contribution)=full_names
```

Which brings us to Supp. figure 1


``` r
row_di=(c("A.A","","A.G","","C.A","","C.G","", "G.A","","G.G","", "T.A","","T.G",""))
omit_di <- rep(row_di,4)


(fig1a <- plot_96_profile(nmf_res$signatures)+
   scale_x_discrete(labels=omit_di)+
   theme(strip.text.y = element_text(angle = 0,size=15),
         strip.text.x = element_text(angle = 0,size=15),
         axis.title.x = element_text(size=15),
         axis.title.y = element_text(size=15),
         axis.text.x  = element_text(size=10, angle=90),
        legend.position = "none"))
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-35-1.png)<!-- -->

And this should go be supp 2 figure 2


``` r
cos_sim_samples_signatures <- cos_sim_matrix(nmf_res$signatures, cosmic[])


plot_cosine_heatmap(cos_sim_samples_signatures,
                    cluster_cols=TRUE) 
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-36-1.png)<!-- -->

Notice the cosine similarities for:

* APOBEC: To `SBS2` and `SBS13`

``` r
flat <- rep (1/96,96)
round(cos_sim_samples_signatures[4,c("SBS2","SBS13")],2)
```

```
##  SBS2 SBS13 
##  0.74  0.65
```

``` r
round(cosine(as.matrix(cbind(nmf_res$signatures[,4], flat)))[1,2],2)
```

```
## [1] 0.29
```

Notice that it is very close to the sum of signatures 2 and 13


``` r
apobec <- cosmic[,"SBS2"] + cosmic[,"SBS13"]
round(cosine(as.matrix(cbind(apobec, nmf_res$signatures[,4])))[1,2],2)
```

```
## [1] 0.97
```


* Tobacco 


``` r
round(cos_sim_samples_signatures[5,c("SBS4")],2)
```

```
## [1] 0.88
```

``` r
round(cosine(as.matrix(cbind(nmf_res$signatures[,5], flat)))[1,2],2)
```

```
## [1] 0.61
```

* MMR


``` r
round(cos_sim_samples_signatures[3,c("SBS1","SBS6","SBS15")],2)
```

```
##  SBS1  SBS6 SBS15 
##  0.90  0.88  0.82
```

``` r
round(cosine(as.matrix(cbind(nmf_res$signatures[,3], flat)))[1,2],2)
```

```
## [1] 0.29
```

And here we combined  them


``` r
dMMR <- cosmic[,"SBS6"] + cosmic[,"SBS1"] + cosmic[,"SBS15"]
round(cosine(as.matrix(cbind(dMMR, nmf_res$signatures[,3])))[1,2],2)
```

```
## [1] 0.96
```


* UV

``` r
round(cos_sim_samples_signatures[2,c("SBS7a","SBS7b")],2)
```

```
## SBS7a SBS7b 
##  0.88  0.92
```

``` r
round(cosine(as.matrix(cbind(nmf_res$signatures[,2], flat)))[1,2],2)
```

```
## [1] 0.28
```

And a higher similarity to the linear combination of `SBS7a` and `SBS7b`:

``` r
uv <- cosmic[,"SBS7a"] + cosmic[,"SBS7b"]
round(cosine(as.matrix(cbind(uv, nmf_res$signatures[,2])))[1,2],2)
```

```
## [1] 0.97
```

* TMZ


``` r
round(cos_sim_samples_signatures[1,c("SBS11")],2)
```

```
## [1] 0.9
```

``` r
round(cosine(as.matrix(cbind(nmf_res$signatures[,1], flat)))[1,2],2)
```

```
## [1] 0.29
```

* Aging/Unknown


``` r
which.max(cos_sim_samples_signatures[6,])
```

```
## SBS5 
##    5
```

``` r
round(cos_sim_samples_signatures[6,c("SBS5")],2)
```

```
## [1] 0.58
```

``` r
#Let's see how flat it is
flat <- rep (1/96,96)
round(cosine(as.matrix(cbind(nmf_res$signatures[,6], flat)))[1,2],2)
```

```
## [1] 0.5
```


## Clinical characteristics

Let's create a function that creates the clinical information for the high tmb samples:


``` r
load_clinical_high_tmb <- function () {
  
  clinical_tbl <- load_high_tmb_cohort() |>
    select(newid, microsatellite.instability.status,MutPerMB, 
           SubmittedDiagnosis,primary.tissue, other.dx, 
           pathology.diagnosis, tissue.of.origin, 
           reportyear,age,Gender) |>
  tibble() |>
  mutate(msi.status = 
           if_else(microsatellite.instability.status == "MSI-H", 
                   "MSI-H", "MSS"))
  
  indelnum_tbl <- variantdf |>
    filter(str_detect(cds.effect,"ins|del")) |>
    dplyr::group_by(newid)|>
    dplyr::summarize(nindel=n())

  snvnum_tbl <- variantdf |>
    filter(!str_detect(cds.effect,"ins|del")) |>
    dplyr::group_by(newid) |>
    dplyr::summarize(nsnvs=n())

  clinical_tbl <- clinical_tbl |>
    inner_join(snvnum_tbl) |>
    left_join(indelnum_tbl) |>
    mutate(nindel = coalesce(nindel,0))
  
  return(clinical_tbl)
  
}

clinical_tbl <- load_clinical_high_tmb()
```



## Plotting sample decomposition

Now let's look at things according to the samples. We will plot signature contribution and do some hierarchical clustering. We start by creating a function that given an nmf object, returns the sample percentual contribution from each mutational signature:



``` r
get_pct_sig <- function(nmf_res) {
  contribution <- t(nmf_res$contribution)
  contribution_norm <- contribution / rowSums(contribution)

  return(contribution_norm)  
}
```

Now we will create a function that given the matrix of mutational signature contributions, plots this matrix as a heatmap dividing into a particular number of clusters


``` r
plot_sig_heatmap <- function(pct_matrix, numclusters, 
                             labels, cluster_method="complete"){

    contribution_palette=colorRampPalette(
      brewer.pal(n = 9, 
                 name = "YlGnBu"))(50)
    Heatmap(pct_matrix, 
           clustering_method_rows = cluster_method,
           row_split=numclusters,
           show_row_names=FALSE,
           row_gap = unit(4, "mm"),
           row_title = labels,
           row_title_rot = 0,
           name='Relative\ncontribution',

           cluster_columns=FALSE,
           col = contribution_palette,
           column_names_rot = 0,
           column_names_centered = TRUE,
           border=TRUE)

}
```

We will test our function using 6 clusters and add labels for each of the clusters


``` r
numclusters=6
cluster_method="ward.D2"
contribution_mat <- get_pct_sig(nmf_res)
cluster_labels =
  c("TMZ-high", "UV-high","dMMR-high",
    "APOBEC-high","Tobacco-high", "Miscellaneous")

set.seed(321)
plot_sig_heatmap(contribution_mat,
                 numclusters,cluster_labels,
                 cluster_method)
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-49-1.png)<!-- -->


We will extend our function by including additional tracks representing the MsI status 


``` r
plot_ext_sig_heatmap <- function(pct_matrix, numclusters, labels, sample_tbl,
                                 cluster_method="complete",
                                 cluster_dist="euclidean"){

    contribution_palette=colorRampPalette(brewer.pal(n = 9,
                                                     name = "YlGnBu"))(50)
    MSI_color <-  colorRampPalette(brewer.pal(n=3,name="Greens"))(2)
    names(MSI_color) <- c("MSS","MSI-H")
    
    annotation <- rowAnnotation(`MSI\nstatus`=sample_tbl$MSI,
                                 col=list(`MSI\nstatus`=MSI_color),
                                 simple_anno_size = unit(1, "cm"),
                                 annotation_name_gp=gpar(fontsize = 12),
                                 annotation_name_rot =0,
                                 gap=unit(0.7,"cm"))
        
    Heatmap(pct_matrix, 
           clustering_method_rows = cluster_method,
           clustering_distance_rows = cluster_dist,
           row_split=numclusters,
           show_row_names=FALSE,
           cluster_columns=FALSE,
           col = contribution_palette,
           column_names_rot = 0,
           column_names_centered = TRUE,
           column_title = "Mutational Signature Contribution", 
           column_title_side = "bottom",
           
           row_gap = unit(4, "mm"),
           row_title = labels,
           row_title_rot = 0,
           border=TRUE,
           name='Percent\nmutational\nsignature',
           
           right_annotation=annotation
    )
  
}
```

And let's use our function to create our Supp. Figure 3




``` r
tissue_levels[length(tissue_levels)]="unknown"

levels.other = c('Soft T. Sarc. NOS', 'Sal. gland. NOS', 
                 'Mel. Unk. Prim.', 'Other') 

sample_tbl <- clinical_tbl |>
  mutate(other.dx=factor(other.dx, levels.other)) |>
  select(newid, msi.status, primary.tissue, other.dx) |>
  dplyr::rename(MSI = msi.status,
                origin=primary.tissue)|>
  mutate(origin = str_replace(origin,"unknown primary","unknown"))|>
  mutate(origin = str_to_title(origin))|>
  mutate(origin =factor(origin, str_to_title(tissue_levels))) 


# Need to collapse to top-10 tissues
# Need to think about color-coding tissue origin

cluster_dist <- "euclidean"
(fig1b <- plot_ext_sig_heatmap(100*contribution_mat,numclusters,
                               cluster_labels,sample_tbl,
                               cluster_method, cluster_dist))
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-51-1.png)<!-- -->

## Relationship between dMMR and MSI

We would like to see the relationship between the amount of TMB explained by dMMR and microsatellite status and number of indels. First let's the relevant information in a tibble


``` r
mmr_pct_tbl <- tibble (
  newid = rownames((contribution_mat)),
  dmmr_pct = contribution_mat[,"dMMR"]) 

mmr_tbl <- clinical_tbl |>
  select(newid,msi.status,MutPerMB,nindel) |>
  dplyr::rename(MSI = msi.status)|>
  inner_join(mmr_pct_tbl) |>
  mutate(tmb_mmr=dmmr_pct*MutPerMB)
```

And let's look at the distribution of TMB from dMMR across MSS vs MSI-h


``` r
mmr_binary_tbl <- mmr_tbl |>
  filter(MSI!="MSI-L")
```



``` r
mmr_tbl |>
  ggplot(aes(x=factor(MSI),y=dmmr_pct))+
  geom_boxplot()+
  theme_minimal()+
  scale_y_continuous(name="Fraction of mutations from dMMR signature")+
  scale_x_discrete("Microsatellite instability status") +
  theme(axis.title.x=element_text(size=15),
        axis.title.y=element_text(size=15),
        axis.text.x=element_text(size=12),
        axis.text.y=element_text(size=12))
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-54-1.png)<!-- -->



``` r
mosaic::favstats(dmmr_pct~MSI, data=mmr_binary_tbl)
```

```
##     MSI          min           Q1     median        Q3       max       mean
## 1 MSI-H 1.450416e-05 3.600637e-01 0.62058786 0.7979937 0.9741424 0.58815115
## 2   MSS 4.426191e-15 1.108928e-05 0.05423967 0.1023449 0.9390188 0.09188144
##          sd   n missing
## 1 0.2737006  31       0
## 2 0.1588227 137       0
```

``` r
lm_model <- lm(dmmr_pct~MSI,mmr_binary_tbl)
summary(lm_model)
```

```
## 
## Call:
## lm(formula = dmmr_pct ~ MSI, data = mmr_binary_tbl)
## 
## Residuals:
##      Min       1Q   Median       3Q      Max 
## -0.58814 -0.09187 -0.03128  0.03333  0.84714 
## 
## Coefficients:
##             Estimate Std. Error t value Pr(>|t|)    
## (Intercept)  0.58815    0.03322   17.71   <2e-16 ***
## MSIMSS      -0.49627    0.03678  -13.49   <2e-16 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Residual standard error: 0.1849 on 166 degrees of freedom
## Multiple R-squared:  0.523,	Adjusted R-squared:  0.5201 
## F-statistic:   182 on 1 and 166 DF,  p-value: < 2.2e-16
```

``` r
library(broom)

tidy(lm_model) |>
kbl()|>
kable_styling()
```

<table class="table" style="margin-left: auto; margin-right: auto;">
 <thead>
  <tr>
   <th style="text-align:left;"> term </th>
   <th style="text-align:right;"> estimate </th>
   <th style="text-align:right;"> std.error </th>
   <th style="text-align:right;"> statistic </th>
   <th style="text-align:right;"> p.value </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> (Intercept) </td>
   <td style="text-align:right;"> 0.5881512 </td>
   <td style="text-align:right;"> 0.0332169 </td>
   <td style="text-align:right;"> 17.70637 </td>
   <td style="text-align:right;"> 0 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> MSIMSS </td>
   <td style="text-align:right;"> -0.4962697 </td>
   <td style="text-align:right;"> 0.0367836 </td>
   <td style="text-align:right;"> -13.49161 </td>
   <td style="text-align:right;"> 0 </td>
  </tr>
</tbody>
</table>

Also, dMMR results in lots of indels, so let's plot that relationship as well


``` r
mmr_tbl |>
  ggplot(aes(x=tmb_mmr,y=nindel))+
  geom_point()+
  geom_smooth(stat="lm")
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-56-1.png)<!-- -->

``` r
mmr_tbl |>
  ggplot(aes(x=dmmr_pct,y=nindel))+
  geom_point()+
  geom_smooth(stat="lm")
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-56-2.png)<!-- -->

``` r
indel_model <- lm(nindel~dmmr_pct,mmr_tbl)
summary(indel_model)
```

```
## 
## Call:
## lm(formula = nindel ~ dmmr_pct, data = mmr_tbl)
## 
## Residuals:
##     Min      1Q  Median      3Q     Max 
## -10.485  -1.679  -0.928   0.612  31.844 
## 
## Coefficients:
##             Estimate Std. Error t value Pr(>|t|)    
## (Intercept)   1.0929     0.4451   2.455   0.0151 *  
## dmmr_pct     15.3271     1.3769  11.132   <2e-16 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Residual standard error: 4.75 on 166 degrees of freedom
## Multiple R-squared:  0.4274,	Adjusted R-squared:  0.424 
## F-statistic: 123.9 on 1 and 166 DF,  p-value: < 2.2e-16
```

``` r
tidy(indel_model) |>
  kbl()|>
  kable_styling()
```

<table class="table" style="margin-left: auto; margin-right: auto;">
 <thead>
  <tr>
   <th style="text-align:left;"> term </th>
   <th style="text-align:right;"> estimate </th>
   <th style="text-align:right;"> std.error </th>
   <th style="text-align:right;"> statistic </th>
   <th style="text-align:right;"> p.value </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> (Intercept) </td>
   <td style="text-align:right;"> 1.092936 </td>
   <td style="text-align:right;"> 0.4451131 </td>
   <td style="text-align:right;"> 2.455413 </td>
   <td style="text-align:right;"> 0.0151032 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> dmmr_pct </td>
   <td style="text-align:right;"> 15.327057 </td>
   <td style="text-align:right;"> 1.3768500 </td>
   <td style="text-align:right;"> 11.131973 </td>
   <td style="text-align:right;"> 0.0000000 </td>
  </tr>
</tbody>
</table>


# Refining the mutational signatures


We would like to refine our mutational signature analysis. We will do that by

1. We will subset to samples from the miscellaneous cluster

2. Fitting to all known mutational signatures from the latest COSMIC SBS

3. We will determine what are the most prevalent signatures from the miscellaneous cluster and add them to COSMIC SBS identified in the NMF analysis

4. We will refit all the samples against the SBS found in 3


## Fitting to known signatures


Let's start by trying to fit using all COSMIC which might result in higher number of signatures


``` r
signatures <-cosmic <- as.matrix(
  read.table('COSMIC_v3.6_SBS_GRCh37.txt', header=TRUE)[,-1])


fit_res <- fit_to_signatures(mut_mat,
                             signatures)
```

Let's create a function that gives us the percentual contribution per signature


``` r
get_pct_sig_fit <- function(fit_res) {
  contribution <- t(fit_res$contribution)
  contribution_norm <- contribution / rowSums(contribution)

  return(contribution_norm)  
}

get_pct_sig_tbl <- function(fit_res) {
  fit_res |>
    get_pct_sig_fit()|>
    as_tibble()|>
    mutate(sample_id = colnames(fit_res$contribution)) 
}


fit_contribution_tbl <- get_pct_sig_tbl(fit_res) 
```

## Adding cluster information


Let's create a tibble with information about the clusters for each sample


``` r
num_signatures <- ncol(contribution_mat)
hc_sample <- hclust(dist(contribution_mat), 
                    method = cluster_method)
clusters <- cutree(hc_sample, k=numclusters)
cluster_names <- c("Misc.","APOBEC-high","Tobacco-high",
                   "UV-high","dMMR-high","TMZ-high")

cluster_levels <- c("TMZ-high", "UV-high","dMMR-high",
                    "APOBEC-high","Tobacco-high","Misc.")

mut_process_tbl <- contribution_mat |>
    as_tibble() |>
    mutate(sample_id = rownames(contribution_mat)) |>
    mutate(cluster_id = factor(cluster_names[clusters],
                               levels=cluster_levels))

mut_all_tbl <- mut_process_tbl |>
  inner_join(fit_contribution_tbl)
```

## New signatures in miscellaneous cluster


Let's create some function that will help us summarize the prevalent mutational signatures in a group of samples



``` r
summarize_signatures <- function(tbl) {
  tbl |>
  pivot_longer(SBS1:last_col()) |>
  filter(value !=0) |>
  dplyr::group_by(name) |>
  dplyr::summarize(avg = median(value),
                   n=n()) |>
  arrange(-n,-avg)
}

summarize_top_signatures <- function(tbl, n=3) {
  tbl |>
  pivot_longer(SBS1:last_col()) |>
  filter(value !=0) |>
  dplyr::group_by(sample_id) |>
  dplyr::slice_max(value, n=n) |>
  dplyr::group_by(name) |>
  dplyr::summarize(n=n(), 
                  avg=mean(value)) |>
  arrange(-n)
}
```


Now we are ready to subset to the miscellaneous cluster



``` r
unknown_cluster_tbl <- mut_all_tbl |>
  filter(cluster_id=="Misc.") |>
  select(sample_id,SBS1:SBS113)
```

And summarize the most common signatures


``` r
summarize_signatures(unknown_cluster_tbl)
```

```
## # A tibble: 74 × 3
##    name      avg     n
##    <chr>   <dbl> <int>
##  1 SBS10b 0.0634    15
##  2 SBS54  0.0893    13
##  3 SBS1   0.0476    12
##  4 SBS87  0.141     11
##  5 SBS15  0.136      9
##  6 SBS21  0.0545     9
##  7 SBS13  0.0321     9
##  8 SBS33  0.0250     8
##  9 SBS98  0.102      7
## 10 SBS106 0.0581     7
## # ℹ 64 more rows
```

We will add to our "fitted" analysis, signatures that are present in at least 9 samples with a 5% contribution


``` r
summarize_signatures(unknown_cluster_tbl) |>
  filter(avg>0.05 & n>=9)
```

```
## # A tibble: 5 × 3
##   name      avg     n
##   <chr>   <dbl> <int>
## 1 SBS10b 0.0634    15
## 2 SBS54  0.0893    13
## 3 SBS87  0.141     11
## 4 SBS15  0.136      9
## 5 SBS21  0.0545     9
```

The following are the signatures we haven't included before

* SBS10b is POLE signature

* SBS15, SBS21 are associated with dMMR.

* SBS54 is possible sequence artifact, germline variant

* SBS87 is "Thiopurine chemotherapy treatment, experimentally validated". Some mentions of Thio-dMMR in the literature



## Refining fit


We will refine our mutational signatures using a subset of the 
reference signatures, including the signatures found in the NMF analysis. We also  added 10b, 21, 54, 87, because they occur in over half of the misc, with at least 5% contribution.



``` r
ref_sigs <- c("SBS1", "SBS2","SBS4",
              "SBS5", "SBS6","SBS7a","SBS7b",
              "SBS10b",
              "SBS11", "SBS13",
              "SBS15","SBS21",
              "SBS54","SBS87")

fit_res <- fit_to_signatures(mut_mat,
                             signatures[,ref_sigs])

refit_tbl <- get_pct_sig_tbl(fit_res)

all_refit_tbl <- refit_tbl |>
  inner_join(mut_process_tbl)
```



## Fit improvement using NLS

Let's create a function that calculates summary stats for the cosine similarity between original profile and the reconstructed profile



``` r
get_summary_cos <- function (mut_mat,rec ) {
  
  cos_sim_matrix(mut_mat, rec) |>
    diag() |>
    summary()
}
```

And let's compare the fit between the original NMF and the fit to a handful of signatures



``` r
get_summary_cos (mut_mat, nmf_res$reconstructed)
```

```
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.4527  0.7582  0.8534  0.8130  0.9092  0.9849
```

``` r
get_summary_cos (mut_mat, fit_res$reconstructed)
```

```
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.5006  0.8009  0.8878  0.8426  0.9349  0.9780
```

The median (IQR) cosine similarity against reconstructed went from 85%(76%-91%) to 89%(81%-93%) 

And let's summarize the fit across clusters



``` r
for (i in 1:numclusters) {
  cluster_tbl <- all_refit_tbl |>
  filter(cluster_id==cluster_names[i]) 
  cluster_names[i] |>print()

  sample_names <- cluster_tbl$sample_id
  rec_nmf <- nmf_res$reconstructed
  
  get_summary_cos (mut_mat[,sample_names],
                   rec_nmf[,sample_names]) |>
    print()
  
  rec_fit <- fit_res$reconstructed
  get_summary_cos (mut_mat[,sample_names],
                   rec_fit[, sample_names]) |>
    print()
}
```

```
## [1] "Misc."
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.4527  0.5925  0.6525  0.6657  0.7238  0.8431 
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.5492  0.6043  0.6789  0.7001  0.7739  0.9219 
## [1] "APOBEC-high"
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.4664  0.7607  0.8215  0.7947  0.8645  0.9296 
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.6322  0.8002  0.8527  0.8463  0.9135  0.9636 
## [1] "Tobacco-high"
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.4602  0.5445  0.5755  0.6009  0.6340  0.7898 
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.5006  0.5372  0.6004  0.6234  0.7036  0.7856 
## [1] "UV-high"
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.5130  0.8651  0.9013  0.8900  0.9394  0.9778 
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.5882  0.8874  0.9251  0.9095  0.9492  0.9780 
## [1] "dMMR-high"
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.7142  0.8533  0.8846  0.8763  0.9303  0.9657 
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.7919  0.8859  0.9123  0.9050  0.9368  0.9705 
## [1] "TMZ-high"
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.7836  0.8675  0.8745  0.8810  0.8943  0.9849 
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.8431  0.8523  0.8523  0.8918  0.9540  0.9575
```

Seems the fit of the Misc improved, although is not very high. Went from 65% (59%-72%) to 68% (60%-77%)



#Analysis of clusters

## Plotting the heatmap of clusters




``` r
plot_first_heatmap <- function(pct_matrix, numclusters, 
                               labels, sample_tbl,
                               col_order,
                               col_labels,
                               cluster_method="complete",
                               cluster_dist="euclidean"){

    contribution_palette=colorRampPalette(
      brewer.pal(n = 9, name = "YlGnBu"))(50)
    MSI_color <-  colorRampPalette(
      brewer.pal(n =3,name = "Greens")) (2)
    
    names(MSI_color) <- c("MSS","MSI-H")
    
    
    tissue_names <- levels(sample_tbl$origin)
    #tissue_color<-colorRampPalette(
    #  brewer.pal(n =length(tissue_names)-1, 
    #             name = "Set3"))(length(tissue_names))
    tissue_color <- c("#FFFFB3", 
                     "#80B1D3",
                     "#B3DE69", 
                     "#C4B295",
                     "#BD89BD",
                     "#F4CFE2",
                     "#DFC464",
                     "#B19DAC",
                     "#8DD3C7",
                     "#D6D0D6",
                     "#FB8072"
                     )
    
    names(tissue_color) <- tissue_names
    
          
     
    annotation <- rowAnnotation(
      annotation_name_side = "top",
      `MSI\nstatus`=sample_tbl$MSI,
      `Tissue\nof origin`=sample_tbl$origin,
      col=list(`MSI\nstatus`=MSI_color,
              `Tissue\nof origin`=tissue_color),
      simple_anno_size = unit(1, "cm"),
      annotation_name_gp=gpar(fontsize = 12),
                              annotation_name_rot =0,
                              gap=unit(0.7,"cm"))
    
    
    
    Heatmap(pct_matrix, 
           clustering_method_rows = cluster_method,
           clustering_distance_rows = cluster_dist,
           row_split=numclusters,
           show_row_names=FALSE,
           cluster_columns=FALSE,
           col = contribution_palette,
           column_names_rot = 90,
           column_names_centered = TRUE,
           column_title = NULL,
           column_title_side = "top",
           column_names_side="top",
           
           row_gap = unit(4, "mm"),
           row_title = labels,
           row_title_rot = 0,
           border=TRUE,
           name='Mutational\nsignature\ncontribution',
           cluster_column_slices=FALSE,
           column_split=col_order,
           right_annotation=annotation,
           #cluster_rows=row_dend,
           top_annotation = HeatmapAnnotation(
              foo = anno_block(gp = gpar(fill = 0),
              labels = col_labels,
              labels_gp = gpar(col = "black", 
                               fontsize = 10,
                               fontface = "bold"
                               )))
    )
  
}
```


We will test our function using 7 clusters and add labels for each of the clusters, and create our Figure 2:


``` r
numclusters=7
cluster_method="ward.D2"
cluster_dist="manhattan"


contribution_mat <- get_pct_sig_fit(fit_res)
cluster_labels = c(
  "UV-high-1", "UV-high-2",
  "dMMR",
  "Tobacco-high",
  "TMZ-high",
  "Clock-like-high",
  "APOBEC-high")


#cluster_labels=1:numclusters
info_tbl <- clinical_tbl |>
  select(newid, microsatellite.instability.status, primary.tissue) |>
  dplyr::rename(MSI = microsatellite.instability.status,
                origin=primary.tissue)|>
  mutate(MSI=ifelse(MSI=="MSI-L","MSS",MSI)) |>
  mutate(MSI=factor(MSI, levels=c("MSS","MSI-H")))|>
  mutate(origin = str_replace(origin,"unknown primary","unknown"))|>
  mutate(origin = str_to_title(origin))|>
  mutate(origin =factor(origin, str_to_title(tissue_levels))) 

sig_order <- c("SBS7a","SBS7b", #UV
               "SBS6","SBS15","SBS21", #dMMR
               "SBS4", #Tobacco
               "SBS11", #TMZ
               "SBS1","SBS5", #Clock
               "SBS2", "SBS13", #Apobec
               "SBS10b", "SBS54", "SBS87" #Other
               )

# How to group signatures
col_order = factor (c("UV","UV",
                          "dMMR", "dMMR", "dMMR",
                          "Tobacco",
                          "TMZ",
                          "Clock", "Clock",
                          "APOBEC", "APOBEC",
                          "POLE",
                          "Artifact",
                          "Thio"),
                        levels = c("UV", "dMMR",
                                   "Tobacco","TMZ",
                                   "Clock","APOBEC",
                                   "POLE", "Artifact",
                                   "Thio"))
col_labels = c("UV", "dMMR","Tobacco", "TMZ",
               "Clock-like", "APOBEC","POLE","Artifact",
               "Thio\npurine")
set.seed(31416)

(fig2 <- plot_first_heatmap(100*contribution_mat[,sig_order],
                            numclusters,
                            cluster_labels,
                            info_tbl,
                            col_order,
                            col_labels,
                            cluster_method, 
                            cluster_dist))
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-69-1.png)<!-- -->

``` r
jpeg ("review.figures/fig.2.jpg", 
     width=13, height=10, units='in',
     res=300, pointsize=20)
fig2
dev.off()
```

```
## png 
##   2
```


## Adding cluster information

Let's add the cluster id to our contribution tibble:



``` r
num_signatures <- ncol(contribution_mat)
hc_sample <- hclust(dist(contribution_mat, 
                         method=cluster_dist), 
                    method = cluster_method)
clusters <- cutree(hc_sample, k=numclusters)

cluster_levels = c(
  "dMMR",
  "APOBEC-high",
  "Tobacco-high",
  "UV-high-1",
  "UV-high-2",
  #"dMMR-1",
  "Clock-like-high",
  "TMZ-high"
)

mut_process_tbl <- contribution_mat %>%
    as_tibble() %>%
    mutate(sample_id = rownames(contribution_mat)) |>
    mutate(cluster_id = factor(cluster_levels[clusters],
                               levels=cluster_labels))
```


And let's plot the average of each cluster to check it makes sense in Supp. Figure 4:



``` r
mut_process_clean <- mut_process_tbl |>
  dplyr::select(-sample_id)

sum_cluster_tbl <- mut_process_clean |>
  dplyr::group_by(cluster_id) |>
  dplyr::summarize(across(everything(),
                          \(x) mean(x, na.rm = TRUE))) 

sum_cluster_mat <- sum_cluster_tbl |>
  select(-cluster_id) |>
  data.matrix()

rownames(sum_cluster_mat) <- sum_cluster_tbl$cluster_id

(sup5 <- heatmap(sum_cluster_mat))
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-71-1.png)<!-- -->

```
## $rowInd
## [1] 5 1 2 4 3 6 7
## 
## $colInd
##  [1]  9  7  3  6  4  2 10  1 11 14  8 13 12  5
## 
## $Rowv
## NULL
## 
## $Colv
## NULL
```


For each of our clusters we find the mutational profile center by adding the counts corresponding to each dinucleotide context:


``` r
cons_tbl <- data.frame(matrix(0, ncol=numclusters, nrow = 96))
colnames(cons_tbl) <- seq(1,numclusters)
row.names(cons_tbl) <- row.names(nmf_res$signatures)

for (i in 1:numclusters) {
    sample_ids <- names(clusters[clusters==i])
    cons_tbl[,i] <- rowSums(mut_mat[,sample_ids])
}
colnames(cons_tbl)=cluster_levels

plot_96_profile(cons_tbl)
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-72-1.png)<!-- -->



## TMB by clusters


We start by joining the mutational signature information from `mut_process_tbl` into the clinical information from `clinical_tbl`



``` r
nclinical_tbl <- clinical_tbl |>
    inner_join(mut_process_tbl, 
               by = join_by(newid==sample_id))
```


Let's get a table of TMB for the five designated clusters and get some summaries


``` r
high_cluster_order <- c("TMZ-high",
                         "UV-high-1",
                         "UV-high-2",
                         "dMMR",
                         "APOBEC-high",
                         "Tobacco-high",
                         "Clock-like-high")

tmb_clinical_tbl <- nclinical_tbl %>%
  mutate(cluster_id =
           factor(cluster_id,levels=high_cluster_order))

cluster_tbl <- tableby(cluster_id ~  MutPerMB ,
                data=tmb_clinical_tbl, 
                total=FALSE,
                control=tableby.control(test=TRUE, total=TRUE, 
                                        numeric.stats=
                                          c("meansd", "median",
                                            "q1q3", "range")))


labels(cluster_tbl) <-  c(MutPerMB="Mut/Mb")


summary(cluster_tbl, digits=1, digits.p=4, 
        digits.pct=1, test=FALSE,pfootnote=FALSE)
```



|                            | TMZ-high (N=6) | UV-high-1 (N=30) | UV-high-2 (N=35) | dMMR (N=37) | APOBEC-high (N=29) | Tobacco-high (N=19) | Clock-like-high (N=12) |
|:---------------------------|:--------------:|:----------------:|:----------------:|:-----------:|:------------------:|:-------------------:|:----------------------:|
|**Mut/Mb**                  |                |                  |                  |             |                    |                     |                        |
|&nbsp;&nbsp;&nbsp;Mean (SD) |  70.0 (53.4)   |   57.4 (25.0)    |   59.5 (35.0)    | 42.1 (18.7) |    36.6 (16.5)     |     31.2 (11.8)     |       27.2 (6.3)       |
|&nbsp;&nbsp;&nbsp;Median    |      54.0      |       52.0       |       47.0       |    40.0     |        28.0        |        26.0         |          25.0          |
|&nbsp;&nbsp;&nbsp;Q1, Q3    |   38.5, 77.8   |    40.5, 72.8    |    30.5, 79.0    | 26.0, 52.0  |     24.0, 50.0     |     23.5, 34.5      |       22.5, 34.0       |
|&nbsp;&nbsp;&nbsp;Range     |  23.0 - 170.0  |   21.0 - 111.0   |   20.0 - 146.0   | 20.0 - 95.0 |    20.0 - 74.0     |     20.0 - 57.0     |      20.0 - 38.0       |

We can visualize the data using the following plot which we use in Sup. Figure 5:


``` r
ggplot(tmb_clinical_tbl, aes(x=cluster_id, y=MutPerMB))+
       geom_boxplot()+
       geom_dotplot(binaxis = "y", stackdir = "center", dotsize=.6)+
       scale_y_log10(name="Mutations per MB",limits=c(10,300))+
       scale_x_discrete(name="Cluster") +
       theme_minimal()+
       theme(axis.title.x=element_text(size=20),
             axis.title.y=element_text(size=20),
             axis.text.x=element_text(size=15,
                                      angle=45),
             axis.text.y=element_text(size=15))
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-75-1.png)<!-- -->

And below we can see the results for the linear model on the log10 TMB for each of the named cluster


``` r
tmb_clinical_tbl <- tmb_clinical_tbl |>
  mutate(cluster_id = factor(cluster_id,
                             levels=rev(high_cluster_order)))

tmb_model <- lm(log10(MutPerMB)~cluster_id,tmb_clinical_tbl)
summary(tmb_model)
```

```
## 
## Call:
## lm(formula = log10(MutPerMB) ~ cluster_id, data = tmb_clinical_tbl)
## 
## Residuals:
##      Min       1Q   Median       3Q      Max 
## -0.39797 -0.14796 -0.02394  0.14933  0.47795 
## 
## Coefficients:
##                        Estimate Std. Error t value Pr(>|t|)    
## (Intercept)             1.42362    0.05832  24.411  < 2e-16 ***
## cluster_idTobacco-high  0.04573    0.07449   0.614  0.54017    
## cluster_idAPOBEC-high   0.10021    0.06934   1.445  0.15038    
## cluster_iddMMR          0.16166    0.06711   2.409  0.01714 *  
## cluster_idUV-high-2     0.27537    0.06758   4.075 7.22e-05 ***
## cluster_idUV-high-1     0.29581    0.06900   4.287 3.11e-05 ***
## cluster_idTMZ-high      0.32888    0.10101   3.256  0.00138 ** 
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Residual standard error: 0.202 on 161 degrees of freedom
## Multiple R-squared:  0.2134,	Adjusted R-squared:  0.184 
## F-statistic: 7.278 on 6 and 161 DF,  p-value: 6.83e-07
```

``` r
par(mfrow=c(2,2)) # Change the panel layout to 2 x 2
plot(tmb_model)
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-76-1.png)<!-- -->

``` r
par(mfrow=c(1,1))
```


And here is a nice table with the estimates. Notice dMMR, UV-high-1, UV-high-2, and TMZ-high are significantly higher than baseline (Clock-like-high)




``` r
conf_tbl <- 10^confint(tmb_model) |>
  as_tibble()
library(broom)
tidy(tmb_model) |>
  select(term,estimate,p.value) |>
  mutate(estimate=10^estimate) |>
  cbind(conf_tbl) |>
  mutate(term=str_replace(term,"cluster_id","")) |>
  mutate(term=str_replace(term,"\\(Intercept\\)","Clock-like-high")) |>
  mutate(estimate = format(estimate,digits=2, nsmall=0),
         p.value = format(p.value, digits=2, scientific=TRUE),
         `2.5 %` = format(`2.5 %`,digits=2, nsmall=0),
         `97.5 %` = format(`97.5 %`,digits=3, nsmall=0)) |>
  kbl() |>
  kable_styling() 
```

<table class="table" style="margin-left: auto; margin-right: auto;">
 <thead>
  <tr>
   <th style="text-align:left;"> term </th>
   <th style="text-align:left;"> estimate </th>
   <th style="text-align:left;"> p.value </th>
   <th style="text-align:left;"> 2.5 % </th>
   <th style="text-align:left;"> 97.5 % </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> Clock-like-high </td>
   <td style="text-align:left;"> 26.5 </td>
   <td style="text-align:left;"> 5.5e-56 </td>
   <td style="text-align:left;"> 20.34 </td>
   <td style="text-align:left;"> 34.58 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> Tobacco-high </td>
   <td style="text-align:left;"> 1.1 </td>
   <td style="text-align:left;"> 5.4e-01 </td>
   <td style="text-align:left;"> 0.79 </td>
   <td style="text-align:left;"> 1.56 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> APOBEC-high </td>
   <td style="text-align:left;"> 1.3 </td>
   <td style="text-align:left;"> 1.5e-01 </td>
   <td style="text-align:left;"> 0.92 </td>
   <td style="text-align:left;"> 1.73 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> dMMR </td>
   <td style="text-align:left;"> 1.5 </td>
   <td style="text-align:left;"> 1.7e-02 </td>
   <td style="text-align:left;"> 1.07 </td>
   <td style="text-align:left;"> 1.97 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> UV-high-2 </td>
   <td style="text-align:left;"> 1.9 </td>
   <td style="text-align:left;"> 7.2e-05 </td>
   <td style="text-align:left;"> 1.39 </td>
   <td style="text-align:left;"> 2.56 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> UV-high-1 </td>
   <td style="text-align:left;"> 2.0 </td>
   <td style="text-align:left;"> 3.1e-05 </td>
   <td style="text-align:left;"> 1.44 </td>
   <td style="text-align:left;"> 2.70 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> TMZ-high </td>
   <td style="text-align:left;"> 2.1 </td>
   <td style="text-align:left;"> 1.4e-03 </td>
   <td style="text-align:left;"> 1.35 </td>
   <td style="text-align:left;"> 3.38 </td>
  </tr>
</tbody>
</table>




## MSI-H by clusters

We first establish the p-value of the association between dMMR-high and MSI-H



``` r
mss_vs_msih_table <- nclinical_tbl |>
 mutate(msi.status = 
          if_else(microsatellite.instability.status=="MSI-H",
                  "MSI-H","other")) |>
  mutate(ncluster_id = if_else(
    (cluster_id=="dMMR") | (cluster_id=="dMMR"),
    "dMMR","other"))


table(mss_vs_msih_table$msi.status, 
      mss_vs_msih_table$ncluster_id) |>
  fisher.test()
```

```
## 
## 	Fisher's Exact Test for Count Data
## 
## data:  table(mss_vs_msih_table$msi.status, mss_vs_msih_table$ncluster_id)
## p-value < 2.2e-16
## alternative hypothesis: true odds ratio is not equal to 1
## 95 percent confidence interval:
##     66.33323 16384.00000
## sample estimates:
## odds ratio 
##   498.6404
```

``` r
table(mss_vs_msih_table$msi.status, 
      mss_vs_msih_table$ncluster_id)
```

```
##        
##         dMMR other
##   MSI-H   30     1
##   other    7   130
```

And below we plot the discordant individual cases and their mutational profiles



``` r
(discordant_tbl <- mss_vs_msih_table |>
  dplyr::filter( (msi.status!="MSI-H" & ncluster_id=="dMMR") |
                  msi.status=="MSI-H" & ncluster_id!="dMMR") |>
   arrange(-MutPerMB)) |>
  dplyr::select(newid, MutPerMB,microsatellite.instability.status, cluster_id) |>
  kbl() |>
  kable_styling()
```

<table class="table" style="margin-left: auto; margin-right: auto;">
 <thead>
  <tr>
   <th style="text-align:left;"> newid </th>
   <th style="text-align:right;"> MutPerMB </th>
   <th style="text-align:left;"> microsatellite.instability.status </th>
   <th style="text-align:left;"> cluster_id </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> F00447 </td>
   <td style="text-align:right;"> 76 </td>
   <td style="text-align:left;"> MSI-H </td>
   <td style="text-align:left;"> UV-high-2 </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F01630 </td>
   <td style="text-align:right;"> 39 </td>
   <td style="text-align:left;"> MSS </td>
   <td style="text-align:left;"> dMMR </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F02766 </td>
   <td style="text-align:right;"> 33 </td>
   <td style="text-align:left;"> MSI-L </td>
   <td style="text-align:left;"> dMMR </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F03901 </td>
   <td style="text-align:right;"> 28 </td>
   <td style="text-align:left;"> MSI-L </td>
   <td style="text-align:left;"> dMMR </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F00600 </td>
   <td style="text-align:right;"> 25 </td>
   <td style="text-align:left;"> MSS </td>
   <td style="text-align:left;"> dMMR </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F00138 </td>
   <td style="text-align:right;"> 25 </td>
   <td style="text-align:left;"> MSS </td>
   <td style="text-align:left;"> dMMR </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F01803 </td>
   <td style="text-align:right;"> 24 </td>
   <td style="text-align:left;"> MSI-L </td>
   <td style="text-align:left;"> dMMR </td>
  </tr>
  <tr>
   <td style="text-align:left;"> F00295 </td>
   <td style="text-align:right;"> 20 </td>
   <td style="text-align:left;"> MSS </td>
   <td style="text-align:left;"> dMMR </td>
  </tr>
</tbody>
</table>

``` r
plot_96_profile(mut_mat[,discordant_tbl$newid])
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-79-1.png)<!-- -->



Let's see the distribution of indels by MSI status



``` r
nindel_tbl <- variantdf |>
  filter(str_detect(cds.effect,"ins|del")) |>
  group_by(newid) |>
  dplyr::summarize(n=n()) |>
  inner_join(nclinical_tbl)

mosaic::favstats(n~microsatellite.instability.status, data=nindel_tbl)
```

```
##   microsatellite.instability.status min Q1 median   Q3 max      mean        sd
## 1                             MSI-H   2  9   12.0 17.5  46 14.225806 8.4447604
## 2                             MSI-L   5  5    5.5  6.0   6  5.500000 0.5773503
## 3                               MSS   1  1    2.0  2.0   8  2.031579 1.3718494
##    n missing
## 1 31       0
## 2  4       0
## 3 95       0
```

``` r
ggplot(nindel_tbl, aes(x=microsatellite.instability.status, y=n)) +
  geom_boxplot()
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-80-1.png)<!-- -->


We will pull mutations in known MMR genes (MLH1, MSH2, MSH6, PMS2):



``` r
variant_disc_tbl <- inner_join(discordant_tbl, variantdf) |>
  select(newid, MutPerMB,gene,
         cds.effect,
         functional.effect,
         protein.effect, SubmittedDiagnosis)

variant_disc_tbl |>
  filter(str_detect(gene,"MSH6|PMS|MLH1|MSH2")) |>
  select(newid, gene,protein.effect,
         SubmittedDiagnosis) 
```

```
## # A tibble: 7 × 4
##   newid  gene  protein.effect        SubmittedDiagnosis                         
##   <chr>  <chr> <chr>                 <chr>                                      
## 1 F00447 MLH1  K688*                 Skin squamous cell carcinoma (SCC)         
## 2 F01630 MSH6  F1088fs*2             Bladder urothelial (transitional cell) car…
## 3 F01630 MSH6  R1024Q                Bladder urothelial (transitional cell) car…
## 4 F02766 MSH6  L1211P                Brain anaplastic astrocytoma               
## 5 F03901 MSH6  R1334Q                Bladder urothelial (transitional cell) car…
## 6 F03901 MLH1  splice site 1989+5G>C Bladder urothelial (transitional cell) car…
## 7 F03901 MSH6  L1060*                Bladder urothelial (transitional cell) car…
```



## Clusters and Tissue of origin

Let's do a couple of checks of UV contribution across non-UV or TMZ clusters, and let's do a summary of TMZ contribution across non-UV clusters


``` r
nclinical_tbl |>
  filter(cluster_id!="UV-high-1" & cluster_id!="UV-high-2" & cluster_id!="TMZ-high") |>
  dplyr::mutate(UV=SBS7a+SBS7b) |>
  summarize(med.UV=median(UV), iqr.UV=iqr(UV))
```

```
## # A tibble: 1 × 2
##    med.UV iqr.UV
##     <dbl>  <dbl>
## 1 0.00919 0.0751
```


``` r
nclinical_tbl |>
  filter(cluster_id!="UV-high-1" |cluster_id!="UV-high-2") |>
  summarize(med.TMZ=median(SBS11), iqr.UV=iqr(SBS11))
```

```
## # A tibble: 1 × 2
##   med.TMZ iqr.UV
##     <dbl>  <dbl>
## 1       0 0.0371
```


For each of the cluster we can summarize the tissue type where it originated:



``` r
ntissue_levels <- c("unknown", tissue_levels[1:length(tissue_levels)-1])
cluster_levels <- high_cluster_order 


sum_nclinical_tbl <- nclinical_tbl %>%
  mutate(primary.tissue  = str_replace(primary.tissue,
                                       "unknown primary", "unknown")) %>%
  mutate(primary.tissue=factor(primary.tissue,levels=ntissue_levels))  %>%
  mutate(cluster_id = fct_recode(cluster_id,
                                 "TMZ" = "TMZ-high",
                                 "UV-1" = "UV-high-1",
                                 "UV-2" = "UV-high-2",
                                 "dMMR"= "dMMR",
                                 "APOBEC"="APOBEC-high",
                                 "Tobacco"="Tobacco-high",
                                 "Clock-like"="Clock-like-high"))


cluster_tbl_tissue <- tableby(cluster_id ~ primary.tissue ,
                        data=sum_nclinical_tbl, 
                        control=tableby.control(test=FALSE, total=TRUE, 
                                        numeric.stats=c("Nmiss", "meansd", "q1q3", "range")))

labels(cluster_tbl_tissue) <-  c(primary.tissue="Primary site")

summary(cluster_tbl_tissue, digits.pct=0)
```



|                                | UV-1 (N=30) | UV-2 (N=35) | dMMR (N=37) | Tobacco (N=19) | TMZ (N=6) | Clock-like (N=12) | APOBEC (N=29) | Total (N=168) |
|:-------------------------------|:-----------:|:-----------:|:-----------:|:--------------:|:---------:|:-----------------:|:-------------:|:-------------:|
|**Primary site**                |             |             |             |                |           |                   |               |               |
|&nbsp;&nbsp;&nbsp;unknown       |   9 (30%)   |   7 (20%)   |   3 (8%)    |    2 (11%)     |  0 (0%)   |      4 (33%)      |    3 (10%)    |   28 (17%)    |
|&nbsp;&nbsp;&nbsp;skin          |  14 (47%)   |  21 (60%)   |   0 (0%)    |     0 (0%)     |  0 (0%)   |      0 (0%)       |    0 (0%)     |   35 (21%)    |
|&nbsp;&nbsp;&nbsp;lung          |   1 (3%)    |   0 (0%)    |   3 (8%)    |    16 (84%)    |  0 (0%)   |      3 (25%)      |    7 (24%)    |   30 (18%)    |
|&nbsp;&nbsp;&nbsp;bladder       |   0 (0%)    |   0 (0%)    |   2 (5%)    |     0 (0%)     |  0 (0%)   |      3 (25%)      |   10 (34%)    |    15 (9%)    |
|&nbsp;&nbsp;&nbsp;colorectal    |   0 (0%)    |   0 (0%)    |   9 (24%)   |     0 (0%)     |  0 (0%)   |      0 (0%)       |    0 (0%)     |    9 (5%)     |
|&nbsp;&nbsp;&nbsp;connective t. |   5 (17%)   |   1 (3%)    |   3 (8%)    |     0 (0%)     |  0 (0%)   |      0 (0%)       |    0 (0%)     |    9 (5%)     |
|&nbsp;&nbsp;&nbsp;breast        |   0 (0%)    |   0 (0%)    |   1 (3%)    |     0 (0%)     |  0 (0%)   |      0 (0%)       |    6 (21%)    |    7 (4%)     |
|&nbsp;&nbsp;&nbsp;prostate      |   0 (0%)    |   0 (0%)    |   6 (16%)   |     0 (0%)     |  0 (0%)   |      0 (0%)       |    0 (0%)     |    6 (4%)     |
|&nbsp;&nbsp;&nbsp;brain         |   0 (0%)    |   0 (0%)    |   1 (3%)    |     0 (0%)     |  4 (67%)  |      0 (0%)       |    0 (0%)     |    5 (3%)     |
|&nbsp;&nbsp;&nbsp;kidney        |   0 (0%)    |   0 (0%)    |   0 (0%)    |     1 (5%)     |  0 (0%)   |      1 (8%)       |    2 (7%)     |    4 (2%)     |
|&nbsp;&nbsp;&nbsp;other         |   1 (3%)    |   6 (17%)   |   9 (24%)   |     0 (0%)     |  2 (33%)  |      1 (8%)       |    1 (3%)     |   20 (12%)    |

Alternative we can visualize it as a heatmap



``` r
tissue_sum_table <- sum_nclinical_tbl |>
  dplyr::group_by(cluster_id, primary.tissue) |>
  dplyr::summarize(n=n()) |>
  ungroup()|>
  pivot_wider(names_from=primary.tissue,
              values_from=n, 
              values_fill=0)

tissue_mat <- tissue_sum_table |>
  dplyr::select(-cluster_id) |>
  data.matrix()

rownames(tissue_mat) <- tissue_sum_table$cluster_id

tissue_mat
```

```
##            unknown skin lung connective t. other bladder colorectal breast
## UV-1             9   14    1             5     1       0          0      0
## UV-2             7   21    0             1     6       0          0      0
## dMMR             3    0    3             3     9       2          9      1
## Tobacco          2    0   16             0     0       0          0      0
## TMZ              0    0    0             0     2       0          0      0
## Clock-like       4    0    3             0     1       3          0      0
## APOBEC           3    0    7             0     1      10          0      6
##            prostate brain kidney
## UV-1              0     0      0
## UV-2              0     0      0
## dMMR              6     1      0
## Tobacco           0     0      1
## TMZ               0     4      0
## Clock-like        0     0      1
## APOBEC            0     0      2
```

``` r
heatmap(tissue_mat,  revC="TRUE", margins=c(6,6))
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-85-1.png)<!-- -->


If we exclude "unknown" tissue types, we have:



``` r
(cluster_total_tbl <-  sum_nclinical_tbl|>
  dplyr::filter(primary.tissue!="unknown primary")|>
  dplyr::count(cluster_id))
```

```
## # A tibble: 7 × 2
##   cluster_id     n
##   <fct>      <int>
## 1 UV-1          30
## 2 UV-2          35
## 3 dMMR          37
## 4 Tobacco       19
## 5 TMZ            6
## 6 Clock-like    12
## 7 APOBEC        29
```

``` r
sum_nclinical_tbl |>
  dplyr::filter(primary.tissue!="unknown primary")|>
  dplyr::group_by(cluster_id, primary.tissue) |>
  dplyr::summarize(high=n()) |>
  dplyr::slice_max(high, n=1, with_ties=FALSE) |>
  inner_join(cluster_total_tbl) |>
  mutate(pct = high/n) |>
  arrange(-pct)
```

```
## # A tibble: 7 × 5
## # Groups:   cluster_id [7]
##   cluster_id primary.tissue  high     n   pct
##   <fct>      <fct>          <int> <int> <dbl>
## 1 Tobacco    lung              16    19 0.842
## 2 TMZ        brain              4     6 0.667
## 3 UV-2       skin              21    35 0.6  
## 4 UV-1       skin              14    30 0.467
## 5 APOBEC     bladder           10    29 0.345
## 6 Clock-like unknown            4    12 0.333
## 7 dMMR       colorectal         9    37 0.243
```

In particular 4 cluster the tissue is over 60% in 

* Tobacco has 94% (16/17) lung
* UV-1 has 67% (14/21) skin
* UV-2 has 75% (21/28) skin
* TMZ is has 67% (4/6) brain



We are interested in calculating a p-value for the association of a particular tissue in a particular cluster


``` r
# We calculate the p-value of the proportion of cases from most abundant
# tissue in each cluster
calc_tissue_pvalue <- function (clusterids, clinical_tbl) {
  
  #Determine most abundant primary tissue in the cluster
  max_tissue <- clinical_tbl %>% 
    filter (cluster_id %in% clusterids) %>% 
    filter (primary.tissue!="unknown primary") %>%
    dplyr::count(primary.tissue) %>% 
    dplyr::slice_max(n) %>%
    pull(primary.tissue)
  
  test_tbl <- clinical_tbl %>%
    mutate(iscluster = if_else(cluster_id %in% clusterids,1,0)) %>%
    mutate(istissue = if_else(primary.tissue==max_tissue,1,0))
  
  fisher.test(table(test_tbl$iscluster,test_tbl$istissue))$p.value
}
```

And we calculate the p-value of the association for homogeneous clusters


``` r
calc_tissue_pvalue(c("UV-high-1","UV-high-2"),nclinical_tbl)
```

```
## [1] 1.830686e-18
```

``` r
calc_tissue_pvalue(c("Tobacco-high"),nclinical_tbl)
```

```
## [1] 1.164047e-11
```

``` r
calc_tissue_pvalue(c("TMZ-high"),nclinical_tbl)
```

```
## [1] 2.319513e-06
```


# Challenging cases analysis

## Challenging cases table 

We start by subsetting the cases in need of clarification, setting up the challenge_tbl tibble, focusing on the CUP and NOS cases


``` r
levels_cup = c("Melanoma (MUP)","Squam. cell carc. (SCC)",
                "Carcinoma",  
                "Urothelial. carc. (UT)", 
               "Adenocarcinoma",
               "Neuroend. carc. (NEC)", 
                "Neuroend. tumor (NET)", "No")

levels_nos = c("Soft T. Sarcoma","Salivary gland","No")


challenge_cluster_order <- c("UV-1","UV-2",
                             "Tobacco","dMMR", 
                             "APOBEC","Clock-like")

bigcluster_levels = c("UV-high\nclusters",
                        "Tobacco-high\ncluster",
                        "dMMR\ncluster",
                        "APOBEC-high\ncluster",
                        "Clock-like-high\ncluster")


# Creating the challenge_tbl

challenge_tbl <- nclinical_tbl |>
  dplyr::filter(primary.tissue == "unknown primary" |
         other.dx=="Sal. gland. NOS" |
         other.dx=="Soft T. Sarc. NOS") |>
  dplyr::rename(sample_id=newid) |>
  dplyr::mutate(cup = case_when(
    str_detect(SubmittedDiagnosis, "adenocarcinoma") ~ "Adenocarcinoma",
    str_detect(SubmittedDiagnosis, "primary carcinoma \\(NOS\\)") 
    ~ "Carcinoma",
    str_detect(SubmittedDiagnosis, "squamous cell") ~
      "Squam. cell carc. (SCC)",
    str_detect(SubmittedDiagnosis, "Unknown primary melanoma") ~ 
      "Melanoma (MUP)",
    str_detect(SubmittedDiagnosis, "neuroendocrine carcinoma") ~ 
      "Neuroend. carc. (NEC)",
    str_detect(SubmittedDiagnosis, "NET") ~ 
      "Neuroend. tumor (NET)",
    str_detect(SubmittedDiagnosis, "urothelial carcinoma") ~ 
      "Urothelial. carc. (UT)",
    .default="No"
    )) |>
  mutate(cup=factor(cup, levels=levels_cup))|>
  dplyr::mutate(nos = case_when(
    str_detect(SubmittedDiagnosis, "Salivary gland") ~ 
      "Salivary gland",
    str_detect(SubmittedDiagnosis, "sarcoma") ~
      "Soft T. Sarcoma",
    .default="No"
    )) |>
  mutate(nos=factor(nos, levels=levels_nos))|>
  mutate(cluster_id = fct_recode(cluster_id,
                                 "UV-1" = "UV-high-1",
                                 "UV-2" = "UV-high-2",
                                 "Tobacco"="Tobacco-high",
                                 "dMMR"= "dMMR",
                                 #"dMMR-2"= "dMMR-2",
                                 "APOBEC"="APOBEC-high",
                                 "Clock-like"="Clock-like-high")) |>
  mutate(cluster_id = factor(cluster_id, 
                             levels=challenge_cluster_order)) |>
  mutate(bigcluster = 
           case_when(
             str_detect(cluster_id,"UV") ~ "UV-high\nclusters",
             str_detect(cluster_id,"dMMR") ~ "dMMR\ncluster",
             .default = str_c(cluster_id,"-high\ncluster")
  )) 


  challenge_tbl <- challenge_tbl |>
  mutate(bigcluster = 
           factor(bigcluster,
                  levels=bigcluster_levels)) |>
  dplyr::arrange(bigcluster, cup, nos) 

# Creating the mutational contribution matrix

challenge_mat <- challenge_tbl |>
    select(contains("SBS")) |>
    data.matrix()
rownames(challenge_mat) <- challenge_tbl$sample_id
```

## Visualizing challenging cases

We create a function using ComplexHeatmap to visualize the results for the challenging cases


``` r
plot_heatmap <- function(pct_matrix, 
                         clinical_tbl,
                         special_cases,
                         col_order,col_labels,
                         row_order, row_labels){

    #Setting up colors for CUP diagnosis
    cup_color=c("pink","#FDB462","#8DA0CB","#FFD92F","#6baed6",
                "#66C2A5","#B3DE69","#D9D9D9")
    names(cup_color) <-levels(clinical_tbl$cup)
    
    #Setting up colors for NOS diagnosis
    nos_color <- c("#FF7F00","#A65628","#D9D9D9" )
    names(nos_color) <- levels(clinical_tbl$nos)
    
    
    #Setting up colors for new diagnosis
    diagnosis_color=c ("#17154FFF",
                       "#2F357CFF",
                       "#6C5D9EFF",
                       "#9D9CD5FF",
                       "#B0799AFF", 
                       "#E48171FF",
                       "#ce4257",
                       "#BF3729FF",
                       "#D9D9D9")
    
    names(diagnosis_color) <-levels(clinical_tbl$new.diagnosis)

    #Setting up colors mut signatures contribution
    contribution_palette=colorRampPalette(
      brewer.pal(n = 9, 
                 name = "YlGnBu"))(50)
    
    # Set up special color/font/face for special cases
    sp_color <- ifelse(
      rownames(pct_matrix) %in% special_cases,
      "firebrick", "black")

    sp_face <- ifelse(
      rownames(pct_matrix) %in% special_cases,
      "bold", "plain")

    sp_size <- ifelse(
      rownames(pct_matrix) %in% special_cases,
      11, 10)

    # Creating the annotation tracks
    right_annotation <- rowAnnotation(
      annotation_name_side = "top",
      `CUP`=clinical_tbl$cup,
      `NOS`=clinical_tbl$nos,
      `Ref\nDiagn.`=clinical_tbl$new.diagnosis,
       col=list(`CUP`=cup_color,
                `NOS`=nos_color,
                `Ref\nDiagn.`=diagnosis_color),
       simple_anno_size = unit(1, "cm"),
       annotation_name_gp=gpar(fontsize = 14),
       annotation_name_rot =0,
       gap=unit(0.5,"cm"),
       
       annotation_legend_param = list(
          `CUP` = list(title =
                         "CUP (Cancer of \nUnknown Primary)\nDiagnosis"),
          `NOS` = list(title = 
                         "NOS (Not Otherwise\nSpecified)\nDiagnosis"),
          `Ref\nDiagn.` = list(title = "Refined Diagnosis")
      ))
    
    top_annotation <- 
      HeatmapAnnotation(
          foo = anno_block(gp = gpar(fill = 0),
          labels = col_labels,
          labels_gp = gpar(col = "black", 
                           fontsize = 11)))

  
    # Calling the heatmap    
    Heatmap(pct_matrix, 
           cluster_rows=FALSE,
           show_row_dend = FALSE,
           row_names_side = "left",
           show_row_names=TRUE,

           row_gap = unit(3, "mm"),
           row_title_rot = 0,
           name='Mutational\nsignature\ncontribution (%)',
           cluster_columns=FALSE,
           col = contribution_palette,
           column_names_rot = 0,
           column_names_centered = TRUE,
           column_names_side="top",
           border=TRUE,
           rect_gp = gpar(col = "white", lwd = 1),
           
           row_split=row_order,
           row_title_gp = 
             gpar( 
               fontsize = 14,
               fontface = "bold"
               ),
           row_names_gp = gpar(col = sp_color,
                               fontsize = sp_size,
                               fontface = sp_face),

           right_annotation=right_annotation,
           
           column_split=col_order,
           column_title="Mutational signatures",
           column_title_gp = 
             gpar( 
               fontsize = 16,
               fontface = "bold"
               ),
           top_annotation = top_annotation 
    )
}
```


Let's create a new column in challenge_tbl for the new diagnosis



``` r
diagnosis_levels = c("Sun-exposed skin melanoma",
                     "Skin primary SCC",
                     "Skin basal cell carc.",
                     "Skin primary Merkel cell carc.",
                     "Cutaneous SCC of head and neck",
                     "Dermal pleomorphic sarc.",
                     "Poorly diff. lung adenocarc.",
                     "Small cell lung carc.",
                     "No"
                     )

challenge_tbl <-
  challenge_tbl |>
  mutate(
    new.diagnosis = case_when (
      bigcluster=="UV-high\nclusters" & SubmittedDiagnosis=="Unknown primary melanoma" ~ "Sun-exposed skin melanoma",
      bigcluster=="UV-high\nclusters" & SubmittedDiagnosis=="Unknown primary squamous cell carcinoma (SCC)" ~ "Skin primary SCC",
      bigcluster=="UV-high\nclusters" & SubmittedDiagnosis=="Unknown primary carcinoma (NOS)"~
      "Skin basal cell carc.",
      bigcluster=="UV-high\nclusters" & SubmittedDiagnosis=="Unknown primary neuroendocrine tumor (NET)"~
      "Skin primary Merkel cell carc.",
      bigcluster=="UV-high\nclusters" & SubmittedDiagnosis=="Salivary gland carcinoma (NOS)"~"Cutaneous SCC of head and neck",
      bigcluster=="UV-high\nclusters" & SubmittedDiagnosis=="Soft tissue sarcoma (NOS)"~"Dermal pleomorphic sarc.",
      bigcluster=="Tobacco-high\ncluster"& SubmittedDiagnosis=="Unknown primary carcinoma (NOS)" ~"Poorly diff. lung adenocarc.",
      bigcluster=="Tobacco-high\ncluster"& SubmittedDiagnosis=="Unknown primary undifferentiated neuroendocrine carcinoma"~"Small cell lung carc.",
       .default = "No"
    )) |>
  mutate(new.diagnosis =factor(new.diagnosis, levels=diagnosis_levels))
```


And let's do our Figure 3:



``` r
sig_order <- c("SBS7a","SBS7b",
               "SBS4", #Tobacco 
               "SBS6","SBS15","SBS21", #dMMR
               "SBS2", "SBS13", #Apobec
               "SBS1","SBS5", #Clock
               "SBS11", #TMZ
               "SBS10b", "SBS54", "SBS87" #Other
               )
col_order <- factor (c("UV","UV",
               "Tobacco",
               "dMMR","dMMR","dMMR",
               "APOBEC","APOBEC",
               "Clock","Clock",
               "TMZ",
               "POLE",
               "Artifact",
               "Thio"),
               levels = c("UV","Tobacco", "dMMR",
                          "APOBEC","Clock","TMZ",
                          "POLE", "Artifact","Thio"))

col_labels <- c("UV","Tobacco","dMMR","APOBEC","Clock-like",
               "TMZ","POLE", "Artifact","Thio\npurine")


row_order <- challenge_tbl$bigcluster
row_labels <- bigcluster_levels


(fig3 <- plot_heatmap(100*challenge_mat[,sig_order],
                      challenge_tbl, 
                      c("F02500","F02262","F00530", "F01870","F02842"),
                      col_order, col_labels,
                      row_order, row_labels))
```

![](Foundation_analysis_short_review_files/figure-html/unnamed-chunk-92-1.png)<!-- -->

``` r
jpeg ("review.figures/fig.3.jpg", 
     width=15, height=12, units='in',
     res=300, pointsize=20)

fig3
dev.off()
```

```
## png 
##   2
```

And let's save a simple version of our challenge cases decomposition



``` r
challenge_tbl |>
  select(sample_id,microsatellite.instability.status,MutPerMB,SubmittedDiagnosis,
         bigcluster, new.diagnosis,
         SBS2:SBS87) |>
write_csv("figure3.csv")
```




## Summary table of challenging cases


Let's make sure the diagnosis are consistent with figure 3



``` r
nchallenge_tbl <- challenge_tbl |>
  mutate (SubmittedDiagnosis = 
            if_else (SubmittedDiagnosis=="Unknown primary carcinoma (NOS)",
                     "Unknown primary carcinoma",SubmittedDiagnosis)) |>
  mutate (SubmittedDiagnosis = 
          if_else (SubmittedDiagnosis=="Unknown primary undifferentiated neuroendocrine carcinoma",
                   "Unknown primary undifferentiated neuroendocrine carcinoma (NEC)",
                   SubmittedDiagnosis))
```


And now let's make sure the diagnosis occur in the same order as in Figure 3


``` r
diagnosis_levels = c("Unknown primary melanoma",
                     "Unknown primary squamous cell carcinoma (SCC)",
                     "Unknown primary carcinoma",
                     "Unknown primary urothelial carcinoma",
                     "Unknown primary adenocarcinoma",
                     "Unknown primary undifferentiated neuroendocrine carcinoma (NEC)",
                     "Unknown primary neuroendocrine tumor (NET)",
                     "Soft tissue sarcoma (NOS)",
                     "Salivary gland carcinoma (NOS)")
nchallenge_tbl <- nchallenge_tbl |>
  mutate(SubmittedDiagnosis = factor(SubmittedDiagnosis,
                                     levels=diagnosis_levels))
```



And let's create our table 1 summarizing our diagnostic challenge cases



|                                                                                  | Overall (N=37) |
|:---------------------------------------------------------------------------------|:--------------:|
|**Mutations per Megabase**                                                        |                |
|&nbsp;&nbsp;&nbsp;Mean (SD)                                                       |  47.5 (23.4)   |
|&nbsp;&nbsp;&nbsp;Q1, Q3                                                          |   28.0, 61.0   |
|&nbsp;&nbsp;&nbsp;Range                                                           |  20.0 - 106.0  |
|**Microsatellite Stability Status**                                               |                |
|&nbsp;&nbsp;&nbsp;MSI-H                                                           |   4 (10.8%)    |
|&nbsp;&nbsp;&nbsp;MSS                                                             |   33 (89.2%)   |
|**Diagnosis**                                                                     |                |
|&nbsp;&nbsp;&nbsp;Unknown primary melanoma                                        |   11 (29.7%)   |
|&nbsp;&nbsp;&nbsp;Unknown primary squamous cell carcinoma (SCC)                   |   4 (10.8%)    |
|&nbsp;&nbsp;&nbsp;Unknown primary carcinoma                                       |   4 (10.8%)    |
|&nbsp;&nbsp;&nbsp;Unknown primary urothelial carcinoma                            |   4 (10.8%)    |
|&nbsp;&nbsp;&nbsp;Unknown primary adenocarcinoma                                  |    2 (5.4%)    |
|&nbsp;&nbsp;&nbsp;Unknown primary undifferentiated neuroendocrine carcinoma (NEC) |    2 (5.4%)    |
|&nbsp;&nbsp;&nbsp;Unknown primary neuroendocrine tumor (NET)                      |    1 (2.7%)    |
|&nbsp;&nbsp;&nbsp;Soft tissue sarcoma (NOS)                                       |   6 (16.2%)    |
|&nbsp;&nbsp;&nbsp;Salivary gland carcinoma (NOS)                                  |    3 (8.1%)    |
|**Age at diagnosis, years**                                                       |                |
|&nbsp;&nbsp;&nbsp;Mean (SD)                                                       |   67.5 (8.7)   |
|&nbsp;&nbsp;&nbsp;Q1, Q3                                                          |   62.0, 74.0   |
|&nbsp;&nbsp;&nbsp;Range                                                           |  46.0 - 83.0   |

Let's compare TMB and Age with cases that are not challenges:



``` r
cmp_tbl <- nclinical_tbl |>
  mutate(is.challenge = if_else(primary.tissue == "unknown primary" |other.dx=="Sal. gland. NOS" |
                              other.dx=="Soft T. Sarc. NOS", T, F))

mosaic::favstats(MutPerMB~is.challenge, data=cmp_tbl)
```

```
##   is.challenge min   Q1 median Q3 max     mean       sd   n missing
## 1        FALSE  20 24.5     39 54 170 45.82443 28.07969 131       0
## 2         TRUE  20 28.0     42 61 106 47.54054 23.43145  37       0
```

``` r
t.test(MutPerMB~is.challenge, data=cmp_tbl)
```

```
## 
## 	Welch Two Sample t-test
## 
## data:  MutPerMB by is.challenge
## t = -0.37576, df = 68.028, p-value = 0.7083
## alternative hypothesis: true difference in means between group FALSE and group TRUE is not equal to 0
## 95 percent confidence interval:
##  -10.829371   7.397145
## sample estimates:
## mean in group FALSE  mean in group TRUE 
##            45.82443            47.54054
```

``` r
mosaic::favstats(age~is.challenge, data=cmp_tbl)  
```

```
##   is.challenge min Q1 median   Q3 max     mean        sd   n missing
## 1        FALSE  28 57     64 72.5  88 63.70229 11.613450 131       0
## 2         TRUE  46 62     67 74.0  83 67.51351  8.684666  37       0
```

``` r
t.test(age~is.challenge, data=cmp_tbl)
```

```
## 
## 	Welch Two Sample t-test
## 
## data:  age by is.challenge
## t = -2.1759, df = 76.167, p-value = 0.03267
## alternative hypothesis: true difference in means between group FALSE and group TRUE is not equal to 0
## 95 percent confidence interval:
##  -7.299672 -0.322775
## sample estimates:
## mean in group FALSE  mean in group TRUE 
##            63.70229            67.51351
```


Seems age is slightly higher when compared to background.

