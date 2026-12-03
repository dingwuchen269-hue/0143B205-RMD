# Breast Cancer Gene Expression Analysis Using R

人類乳癌相關基因表現分析（個人作業）

## 1. Research Purpose 研究目的
比較正常組與腫瘤組的模擬基因表現，觀察細胞週期及乳癌相關基因的變化，並練習可重現的 R 資料分析。

## 2. Data set 資料集
本專案使用自行建立的教學模擬資料（固定亂數種子 42），不是 TCGA 或真實患者資料。包含 12 個基因、Normal 與 Tumor 各 6 個模擬樣本，數值為模擬 log2 表現量。資料位於 `data/expression.csv`。

## 3. Analysis Strategy 分析策略
1. 匯入資料並檢查缺失值與重複基因。
2. 將寬格式資料轉為長格式，依樣本名稱分組。
3. 計算各組平均值、標準差與平均 log2 表現差異。
4. 繪製平均值 ± SD 長條圖與 row z-score 熱圖。
5. 解讀模擬結果並說明限制。

## 4. R Code and Analysis

> 目前預覽圖與摘要由 Python 依相同資料及統計定義生成；R Markdown 尚未實際 Knit。

### setup

```r
library(ggplot2)
library(dplyr)
library(tidyr)
library(knitr)
expr <- read.csv("data/expression.csv")
stopifnot(!anyNA(expr), !anyDuplicated(expr$Gene))
str(expr)
```

### summary

```r
long <- expr |> pivot_longer(-Gene, names_to="Sample", values_to="Expression") |> mutate(Group=ifelse(grepl("^Normal_", Sample), "Normal", "Tumor"))
summary_table <- long |> group_by(Gene, Group) |> summarise(Mean=mean(Expression), SD=sd(Expression), .groups="drop")
kable(summary_table, digits=2)
```

| Gene   |   Normal mean |   Tumor mean |   Difference |
|:-------|--------------:|-------------:|-------------:|
| MKI67  |          3.83 |         6.81 |         2.98 |
| CCNB1  |          5.05 |         7.05 |         2.01 |
| CDK1   |          5.02 |         6.88 |         1.87 |
| TOP2A  |          4.08 |         6.27 |         2.19 |
| BIRC5  |          4.07 |         5.86 |         1.78 |
| ESR1   |          9.16 |         7.35 |        -1.81 |
| PGR    |          8.01 |         5.93 |        -2.08 |
| GATA3  |          8.07 |         6.88 |        -1.19 |
| TP53   |          5.99 |         6.24 |         0.25 |
| BRCA1  |          6.02 |         6.07 |         0.05 |
| EGFR   |          5.02 |         5.73 |         0.71 |
| ERBB2  |          5.81 |         7.39 |         1.58 |

### expression

```r
ggplot(summary_table, aes(Gene, Mean, fill=Group)) +
 geom_col(position=position_dodge(0.8), width=0.7) +
 geom_errorbar(aes(ymin=Mean-SD, ymax=Mean+SD), position=position_dodge(0.8), width=0.2) +
 scale_fill_manual(values=c(Normal="#477ca8", Tumor="#ce705c")) +
 labs(y="Simulated log2 expression", x=NULL) + theme_bw() +
 theme(axis.text.x=element_text(angle=45,hjust=1))
```

![expression](figure-gfm/expression-1.png)

### heatmap

```r
mat <- as.matrix(expr[,-1]); rownames(mat) <- expr$Gene
z <- t(scale(t(mat)))
heat <- as.data.frame(as.table(z)); names(heat) <- c("Gene","Sample","Z")
ggplot(heat,aes(Sample,Gene,fill=Z)) + geom_tile() +
 scale_fill_gradient2(low="#2166ac",mid="white",high="#b2182b") + theme_bw() +
 theme(axis.text.x=element_text(angle=45,hjust=1))
```

![heatmap](figure-gfm/heatmap-1.png)

## 5. Results and Conclusion 結果與結論
在模擬資料中，MKI67 的平均 log2 表現差異為 2.98，PGR 為 -2.08。這些方向反映預先設定的模擬條件，不代表實際乳癌患者的生物學證據。此作業示範資料整理與視覺化；未進行顯著性檢定或 GO、KEGG、FGSEA，因為少量預選基因不足以支持完整轉錄體富集分析。未來可使用真實全轉錄體資料進行 DESeq2 與富集分析。

## 6. Reproducibility
參考課程格式：https://github.com/paristzou/RMD_Github 。本專案的資料與分析設計獨立建立。

在 RStudio 執行 `install.R`，再執行 `rmarkdown::render("analysis.Rmd", output_file="README.md")`。
