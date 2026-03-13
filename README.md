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

To install the required R packages, you can execute the following code：

install.packages(c("tidyverse","pheatmap","clusterProfiler","org.Mm.eg.db","fgsea","ggplot2","VennDiagram","grid","data.table"))


Typical installation time: <5 minutes on a standard desktop computer.

---

# Demo

A small demo dataset is provided to demonstrate the analysis workflow.


Expected run time: ~10 minutes on a normal desktop computer.

---

# Instructions for use

Users can replace the demo dataset with their own dataset in CSV format.

All figures in the manuscript can be reproduced by running: 

code_demo.R

