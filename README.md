# Code for: Browning of subcutaneous adipose tissue alleviates skin fibrosis by releasing batokine Proteoglycan 4

This repository contains the R scripts used to reproduce the analyses and figures reported in the manuscript:

"Browning of subcutaneous adipose tissue alleviates skin fibrosis by releasing batokine Proteoglycan 4"

Author: Qian Zhang 
Affiliation: Department of Plastic and Cosmetic Surgery, Nanfang Hospital, Southern Medical University, 1838 Guangzhou North Road, Guangzhou, Guangdong 510515, P. R. China
Contact: zhangqian334@126.com

---

# Overview

This repository provides the R scripts used for data preprocessing, statistical analysis, and figure generation for the manuscript. A small demo dataset is included to allow reviewers and readers to run the analysis pipeline and reproduce representative outputs.

---

# System Requirements

## Software

R (version ≥ 4.2 recommended)

Required R packages:

- tidyverse
- pheatmap
- clusterProfiler
- org.Mm.eg.db
- fgsea
- ggplot2
- VennDiagram
- grid
- data.table


Additional packages may be required depending on the specific analysis.

## Operating Systems Tested

- macOS
- Windows 10/11
- Linux (Ubuntu)

## Hardware Requirements

No non-standard hardware is required.  
The analysis can be performed on a standard desktop computer (≥8 GB RAM recommended).

---

# Installation Guide

Install the required R packages:

```r
install.packages(c("tidyverse","pheatmap","clusterProfiler","org.Mm.eg.db","fgsea","ggplot2","VennDiagram","grid","data.table"))