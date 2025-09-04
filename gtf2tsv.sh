# 假设已下载并解压 GTF 文件（Danio_rerio.GRCz11.111.gtf）
awk -F '\t' 'BEGIN{OFS="\t"} !/^#/ {
  # 初始化变量
  tx_id = ""; tx_version = ""; gene_name = ""; gene_id = ""; gene_version = "";
  
  # 分割第9列的属性（如 "transcript_id "ENSDART00000000001"; gene_version "1"; ..."）
  n = split($9, attrs, /;/);
  for (i=1; i<=n; i++) {
    # 去除首尾空格
    gsub(/^[ \t]+|[ \t]+$/, "", attrs[i]);
    
    # 提取转录本ID和版本
    if (attrs[i] ~ /^transcript_id "/) {
      tx_id = substr(attrs[i], 16, length(attrs[i])-16);  # 提取ID
    } else if (attrs[i] ~ /^transcript_version "/) {
      tx_version = substr(attrs[i], 21, length(attrs[i])-21);  # 提取版本号
    }
    
    # 提取基因名称
    else if (attrs[i] ~ /^gene_name "/) {
      gene_name = substr(attrs[i], 12, length(attrs[i])-12);
    }
    
    # 提取基因ID和版本
    else if (attrs[i] ~ /^gene_id "/) {
      gene_id = substr(attrs[i], 10, length(attrs[i])-10);  # 提取ID
    } else if (attrs[i] ~ /^gene_version "/) {
      gene_version = substr(attrs[i], 15, length(attrs[i])-15);  # 提取版本号
    }
  }
  
  # 拼接 ID 和版本号（如 ENSDART00000000001 + 1 → ENSDART00000000001.1）
  if (tx_id != "" && tx_version != "" && gene_name != "" && gene_id != "" && gene_version != "") {
    full_tx = tx_id "." tx_version;       # 完整转录本ID（带版本）
    full_gene_id = gene_id "." gene_version;  # 完整基因ID（带版本）
    print full_tx, gene_name, full_gene_id;  # 输出三列
  }
}' refs/dre/Danio_rerio.GRCz11.111.gtf | sort -u > fastagtf/danRer11_transcript2gene.tsv
