Following [this github question about sc.pp.normalize_total](https://github.com/scverse/scanpy/issues/1364), user LuckyMD recommends potentially abandoning the `normalize_total` and the consequent log transform (these are useful for downstream models that assume normal-ish distributions) in favor of more flexible models like scVI

better mitochrondrial filtering?

SPECTRAL dimensionality reduction and MAGIC algorithm for scATAC imputation and data smoothing

TFIDF and LSI instead of log norm and PCA for ATACseq

test DEseq2 on our bulk RNA seq stuff to compare to edgeR. Maybe its worth converting since there is a PyDESeq2 python library

include covariates in DE analyis like sequencing depth and number of cells the gene was found in. do this for both bulkized whole brain and pseudobulked clusters
