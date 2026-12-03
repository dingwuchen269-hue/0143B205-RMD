# Human Breast Cancer Transcriptome Analysis Using R

人類乳癌全轉錄體差異表現及功能富集分析（個人作業）

## 1. Research Purpose 研究目的
比較同一患者的乳癌與鄰近正常組織，探索差異表現基因、生物功能及訊息傳遞路徑。

## 2. Data set 資料集
| Item | Description |
|---|---|
| Source | [NCI GDC](https://portal.gdc.cancer.gov/) |
| Project | TCGA-BRCA |
| Data | STAR - Counts, unstranded raw RNA-seq counts |
| Groups | Primary Tumor / Solid Tissue Normal |
| Sampling | Up to 20 matched patient pairs, seed 42 |
| Gene coverage | All available genes before low-count filtering |

真實資料由程式下載，並非原本的 12 基因模擬資料。實際樣本及基因數須執行後確認。

## 3. Analysis Strategy 分析策略
1. TCGAbiolinks 下載資料，選擇配對樣本。
2. DESeq2 過濾低表現基因，使用 `~patient+group` 配對模型。
3. PCA、Volcano、Heatmap：探索資料及差異基因。
4. DEG：BH FDR < 0.05 且 |log2FC| > 1。
5. GO：BP、MF、CC，分開分析上調與下調基因；使用可映射且有調整後 p 值的基因作背景。
6. KEGG：人類路徑富集，分開分析上調與下調基因。
7. FGSEA：MSigDB Hallmark，使用所有可映射且 Wald statistic 有限的基因排序，不限顯著 DEG；正 NES 表示偏向腫瘤組。
8. 結果與限制：富集不代表因果，鄰近正常組織不等同健康人組織，配對子集未必代表全部乳癌。

## 4. Run the analysis 執行方式
在 RStudio 將工作目錄設定為本專案，開啟 `analysis.Rmd`。先執行：

```r
source('install.R')
rmarkdown::render('analysis.Rmd', output_file='report.md')
```

成功後可將 report.md 改名為 README.md（建議先保留此說明）。圖表會存於 `figure-gfm/`，表格於 `results/`。需要網路、足夠磁碟空間、R 與 Pandoc（RStudio 通常內建）。可在 Rmd 的 YAML 修改 max_pairs，例如 50。

## 5. Results 結果
尚未執行真實資料分析，故不提供假造的富集結果或圖表。執行後才會產生 GO、KEGG、FGSEA、PCA、Volcano、Heatmap 等圖與統計表。若沒有顯著富集，不應解讀為路徑已被證實改變。

## References
- [Course example](https://github.com/paristzou/RMD_Github)
- [TCGAbiolinks](https://bioconductor.org/packages/TCGAbiolinks/)
- [DESeq2](https://bioconductor.org/packages/DESeq2/)
- [clusterProfiler](https://bioconductor.org/packages/clusterProfiler/)
- [fgsea](https://bioconductor.org/packages/fgsea/)
- [MSigDB](https://www.gsea-msigdb.org/)
