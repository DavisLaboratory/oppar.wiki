OPPAR comes with four functions: 

- `opa()` generates the outlier profile
- `getSampleOutlier()` is used to extract the outliers detected for a given sample(s)
- `getSubtypeProbes()` is used to extract the outliers for a group of related samples e.g subtypes
- `mgsva()` the modified gsva function


This Wiki illustrates a possible workflow for OPPAR, using [Breast Cancer Metastasis data](http://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE46141).





## Outlier Profile Analysis by `opa()`

`opa` returns the outlier profile matrix, which is a matrix of -1 ( for down-regulated outliers), 0 ( not an outlier) and 1 (up-regulated outlier). For more information see `?opa`

OPPAR comes with an example data set [(GEO:GSE46141)](http://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE46141), which are samples taken from breast cancer local tumors and those metastasized to liver, bone, lymph node etc (please see the link for more information). The CELL files were downloaded from GEO, and were normalized using `rma` in `affy` package.
Probes with no annotation were removed, and the log2 transformed normalized data were stored in an ExpressionSet object called `eset`.

```{r}
library(oppar)
library(Biobase)
data(GSE46141)

# defining the group variable
group <- sapply(pData(eset)$source_name, function(x){ ifelse(x == "breast",0,1)})
group <- factor(group)

# running opa with default values for lower. quantile = 0.05 
# and upper.quantile = 0.95 . see ?opa for more information
bcm.opa <- opa(eset,group=group)
bcm.opa

```

The matrix containing the outlier profiles is called `profileMatrix` and can be accessed using the $ operand.
The `upper.quantile` and `lower.quantile` parameters used to run the function can also be retrieved using this
operand.

```{r}
bcm.opa$profileMatrix
bcm.opa$upper.quantile
bcm.opa$lower.quantile
```
Below is a heatmap of the detected outlier probes .

```{r}
library(RColorBrewer)
library(gplots)
hmcol <- colorRampPalette(brewer.pal(9,"GnBu"))(100)
cols <- palette(brewer.pal(8,"Dark2"))[as.numeric(pData(eset)$source_name)]
heatmap.2(exprs(eset)[rownames(exprs(eset)) %in% rownames(bcm.opa$profileMatrix), ],
					trace = "none",
					ColSideColors = cols,
					col = hmcol,
					Rowv = TRUE,
					Colv = TRUE,
					labRow = fData(eset)$GeneSymbol[rownames(exprs(eset)) %in% rownames(bcm.opa$profileMatrix)],
					labRow = NULL,
					cexRow = 0.25)
legend("topright",legend= as.character(subtypes),
       fill=c("#E7298A","#7570B3","#E6AB02","gray40","#A6761D",
       			 "#D95F02","#1B9E77","#66A61E"),
       border=FALSE, bty="n", y.intersp = 0.8, cex=0.4)


```

As it can be seen, using the outlier probes, we could cluster the majority of breast(the controls) samples. Also, there are a group of genes that are highly expressed in liver samples, but have a very low expression in other samples. 


## getSampleOutlier()

`getSampleOutlier` retrieves the individual outlier profiles for one or more samples. Either sample names, or their corresponding indices in the `profileMatrix` can be used to extract sample-specific profiles.
Here, we retrieve the outlier profile for sample "GSM1124899"

```{r}
getSampleOutlier(bcm.opa, "GSM1124899")

```


## getSubtypeProbes()

To retrieve the outlier profile for a group of related samples, such as liver samples, `getSubtypeProbes`
is used.


```{r}
#get the index of the samples taken from liver
index <- which(pData(eset)$source_name == "liver")
samples <- rownames(pData(eset)[index,])
samples <- match(samples, colnames(bcm.opa$profileMatrix))
samples <- Reduce(c,samples)

liver.subtype.outlier <- getSubtypeProbes(bcm.opa, samples)
liver.subtype.withAnno <- lapply(liver.subtype.outlier,
																function(x){
																	droplevels(fData(eset)$GeneSymbol[rownames(fData(eset)) %in% x])
																	})
liver.subtype.withAnno

```
