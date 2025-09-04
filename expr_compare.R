conda_lib <- "/home/jinmengmeng/anaconda3/envs/py3_env/lib/R/library"  # 替换为你的路径
.libPaths(c(conda_lib, .libPaths()))  # 将 Conda 路径放到最前面

# 验证路径是否生效（可选，用于调试）
cat("当前 R 库路径：\n")
print(.libPaths())

# run_compare.R
library(tidyverse)
library(uwot)
library(glmpca)
library(patchwork)
library(irlba)

# --------------------------
# 你的expr_compare.R代码（无需修改）
# --------------------------
## compare the expression
load("./data/expr_data.Rdata")
mean_of_log <- function(x) {
    xx <- log2(mean(2^x - 1) + 1)
    return(xx)
}

mean_of_mat <- function(mat){
    xx <- apply(mat, 1, mean_of_log)
    names(xx) <- rownames(mat)
    return(xx)
}

# 转录本水平对比图
pdata <- data.frame(tp_FL = mean_of_mat(norm_tp[, grep("FL_PN", colnames(norm_tp))]),
                    tp_S2 = mean_of_mat(norm_tp[, grep("S2_PN", colnames(norm_tp))]),
                    tps = rownames(norm_tp),
                    stringsAsFactors = F)
pdata <- pdata[!(pdata$tp_FL < 0.5 & pdata$tp_S2 < 0.5), ]
p1 <- ggplot(pdata, aes(x = tp_FL, y = tp_S2)) +
            geom_point(shape = 16, size = 1, color = "grey", alpha = 0.9) +
            geom_density_2d_filled(contour_var = "density", bins = 9, alpha = 0.75) +
            scale_fill_brewer() +
            theme_bw() +
            coord_fixed() +
            geom_abline(intercept = 0, slope = 1, color="red", 
                 linetype="dashed", size=1.5) +
            labs(x = "FL-seq PN", y = "SMART-seq2 PN", title = "transcript abundance") + 
            theme(panel.grid.major = element_blank(),
                panel.grid.minor = element_blank(),
                axis.line = element_line(colour = "black", linewidth = 0.3),
                legend.position = "none")
ggsave("./report/expr_tp_compare.jpeg", p1, width = 5, height = 5, units = "in", dpi = 300)

# 基因水平对比图
pdata <- data.frame(tp_FL = mean_of_mat(norm_gene[, grep("FL_PN", colnames(norm_gene))]),
                    tp_S2 = mean_of_mat(norm_gene[, grep("S2_PN", colnames(norm_gene))]),
                    tps = rownames(norm_gene),
                    stringsAsFactors = F)
pdata <- pdata[!(pdata$tp_FL < 0.5 & pdata$tp_S2 < 0.5), ]
p2 <- ggplot(pdata, aes(x = tp_FL, y = tp_S2)) +
            geom_point(shape = 16, size = 1, color = "grey", alpha = 0.9) +
            geom_density_2d_filled(contour_var = "density", bins = 9, alpha = 0.75) +
            scale_fill_brewer() +
            theme_bw() +
            coord_fixed() +
            geom_abline(intercept = 0, slope = 1, color="red", 
                 linetype="dashed", size=1.5) +
            labs(x = "FL-seq PN", y = "SMART-seq2 PN", title = "gene abundance") + 
            theme(panel.grid.major = element_blank(),
                panel.grid.minor = element_blank(),
                axis.line = element_line(colour = "black", linewidth = 0.3),
                legend.position = "none")
ggsave("./report/expr_gene_compare.jpeg", p2, width = 5, height = 5, units = "in", dpi = 300)

# UMAP/PCA/GLM-PCA降维分析
## Run umap
set.seed(123)
umap_result <- umap(t(norm_gene), n_neighbors = 15, min_dist = 0.1, n_components = 2)
pdata <- as.data.frame(umap_result[, 1:2]) %>% 
                setNames(., c("UMAP_1", "UMAP_2")) %>%
                rownames_to_column("sample") %>% 
                mutate(library = meta$library[match(sample, meta$sample)])
p_umap <- ggplot(pdata, aes(x = UMAP_1, y = UMAP_2, color = library, fill = library)) +
        geom_point(shape = 21, alpha = 0.9, size = 2) +
        theme_classic() +
        labs(title = "UMAP")

## run PCA
pca_result <- prcomp(t(norm_gene[rowSums(norm_gene > 0.1) >= 4, ]), scale. = TRUE)
pdata <- as.data.frame(pca_result$x[, 1:2]) %>% 
                rownames_to_column("sample") %>% 
                mutate(library = meta$library[match(sample, meta$sample)])
p_pca <- ggplot(pdata, aes(x = PC1, y = PC2, color = library, fill = library)) +
        geom_point(shape = 21, alpha = 0.9, size = 2) +
        theme_classic() +
        labs(title = "PCA")

## RUN GLM-PCA
glmpca_res <- glmpca(Y = expr_gene[rowSums(expr_gene > 0) >= 4, ], L = 10, fam = "poi", scale = TRUE)
pdata <- glmpca_res$factors[, 1:2]
pdata$sample <- rownames(pdata) 
pdata <- pdata %>%
            mutate(library = meta$library[match(sample, meta$sample)])
p_glm <- ggplot(pdata, aes(x = dim1, y = dim2, color = library, fill = library)) +
        geom_point(shape = 21, alpha = 0.9, size = 2) +
        theme_classic() +
        labs(title = "GLM-PCA")

# 合并降维图
pcbn <- patchwork::wrap_plots(p_pca, p_umap, p_glm, ncol = 3, guides = "collect") &
            theme(legend.position = "bottom")
ggsave("./report/expr_clusters.jpeg", pcbn, width = 5 * 3, height = 6, units = "in", dpi = 300)

cat("expr_compare.R运行完成！已生成3张图像：\n")
cat("./report/expr_tp_compare.jpeg（转录本对比）\n")
cat("./report/expr_gene_compare.jpeg（基因对比）\n")
cat("./report/expr_clusters.jpeg（降维分析）\n")
