conda_lib <- "/home/jinmengmeng/anaconda3/envs/py3_env/lib/R/library"  # 替换为你的路径
.libPaths(c(conda_lib, .libPaths()))  # 将 Conda 路径放到最前面

# 验证路径是否生效（可选，用于调试）
cat("当前 R 库路径：\n")
print(.libPaths())

library(tidyverse)

## extract gene expression (TP level and gene level)
tp2gene <- read_tsv("./fastagtf/danRer11_transcript2gene.tsv", col_names = FALSE) %>%
            rename(transcript = "X1", gene = "X2", gene_id = "X3")

meta <- tibble(library = rep(c("S2_PN_241208", "FL_PN_241208"), each = 100),
                idx = rep(paste0("BC10_", 1:100), 2)) %>%
                mutate(sample = paste0(library, "_", idx))

log_norm <- function(mat, scale.factor = 1e4){
    libsize <- Matrix::colSums(mat)
    norm <- log2(t(t(mat) * scale.factor/libsize) + 1)
    return(norm)
}


tps <- read_tsv("./counts/S2_PN_241208_BC10_1/quant.sf", col_names = TRUE)$Name
raw_tp <- lapply(1:nrow(meta), function(x) {
    print(x)
    smp <- meta$sample[x]
    tb <- read_tsv(sprintf("./counts/%s/quant.sf", smp), col_names = TRUE)
    ct_vec <- setNames(tb$NumReads, tb$Name)

    if (length(ct_vec) != length(tps)){
        stop("length of tps and ct_vec not equal")
    }
    ct_vec <- ct_vec[tps]
    return(ct_vec)
}) %>%
    do.call(cbind, .)
colnames(raw_tp) <- meta$sample
expr_tp <- raw_tp[, colSums(raw_tp) >= 2000]
norm_tp <- log_norm(expr_tp, scale.factor = 1e6)


genes <- read_tsv("./counts/S2_PN_241208_BC10_1/quant.genes.sf", col_names = TRUE)$Name
raw_gene <- lapply(1:nrow(meta), function(x) {
    print(x)
    smp <- meta$sample[x]
    if (!file.exists(sprintf("./counts/%s/quant.genes.sf", smp))){
        ct_vec <- setNames(rep(0, length(genes)), genes)
    } else {
        tb <- read_tsv(sprintf("./counts/%s/quant.genes.sf", smp), col_names = TRUE)
        ct_vec <- setNames(tb$NumReads, tb$Name)
        if (length(ct_vec) != length(genes)){
            stop("length of genes and ct_vec not equal")
        }
        ct_vec <- ct_vec[genes]
    }
    
    return(ct_vec)
}) %>%
    do.call(cbind, .)
colnames(raw_gene) <- meta$sample
expr_gene <- raw_gene[, colSums(raw_gene) >= 2000]
norm_gene <- log_norm(expr_gene, scale.factor = 1e6)

save(meta, tp2gene, raw_tp, raw_gene, expr_tp, expr_gene, norm_tp, norm_gene, file = "./data/expr_data.Rdata")


