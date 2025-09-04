# 1. 定义批量定量函数
salmon_quant_batch() {
  clean_dir=$1    # 质控后的数据目录（如./S2_clean）
  output_root=$2  # 定量结果根目录（./counts）
  prefix=$3       # 样本前缀（S2或FL）
  
  for fq in ${clean_dir}/${prefix}_PN_241208_*.fastq.gz; do
    # 提取样本名（如S2_PN_241208_1）
    sample_name=$(basename ${fq%_filtered.fastq.gz})
    # 定量输出目录（如./counts/S2_PN_241208_1）
    quant_dir=${output_root}/${sample_name}
    echo "?????"
    echo "${quant_dir}"
    mkdir -p ${quant_dir}
    
    # Salmon定量（长读长模式，输出基因水平需--geneMap）
    salmon quant -l A -i ./salmon_index -r ${fq} -p 8 -o ${quant_dir} --geneMap ./fastagtf/danRer11_transcript2gene.tsv --validateMappings
#     -l A
#     --long \  # 长读长模式
#     -i ./salmon_index \
#     -r ${fq} \  # 单端长读长
#     -p 8 \
#     -o ${quant_dir} \
#     --geneMap ./fastagtf/danRer11_transcript2gene.tsv \  # 衔接你的tp2gene文件
#     --validateMappings  # 严格验证映射（提高定量准确性）
  done
}

# 2. 运行定量（分别处理S2和FL）
# 注意：将./fastagtf/danRer11_transcript2gene.tsv替换为你的实际路径
salmon_quant_batch ./S2_clean ./counts "S2"
salmon_quant_batch ./FL_clean ./counts "FL"

# 3. 验证定量结果（应生成quant.sf和quant.genes.sf）
echo "S2定量结果示例：$(ls ./counts/S2_PN_241208_1/)"
echo "FL定量结果示例：$(ls ./counts/FL_PN_241208_1/)"
