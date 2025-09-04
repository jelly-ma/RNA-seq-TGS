# 1. 定义批量质控函数（避免重复代码）
quality_filter() {
  input_dir=$1    # 输入拆分后的目录（如./S2_demux）
  output_dir=$2   # 输出质控后的目录（如./S2_clean）
  prefix=$3       # 样本前缀（S2或FL，对应meta中的S2_PN_241208/FL_PN_241208）
  
  # 循环处理每个Barcode样本
  for barcode in ${input_dir}/BC10-*.fastq.gz; do
    # 提取Barcode编号（如BC10-1）
    bc_name=$(basename ${barcode%.fastq.gz})
    # 输出文件名（如S2_PN_241208_BC10_1_filtered.fastq.gz）
    output_name=${prefix}_PN_241208_${bc_name#BC10-}_filtered.fastq.gz
    
    # 过滤：Q≥10，长度≥500bp
    zcat ${barcode} | \
    NanoFilt -q 10 -l 500 | \
    gzip > ${output_dir}/${output_name}
    
    # 统计质控前后读段数（可选，用于质控报告）
    echo -n "${output_name} 原始读段数："
    zcat ${barcode} | wc -l | awk '{print $1/4}'
    echo -n "${output_name} 过滤后读段数："
    zcat ${output_dir}/${output_name} | wc -l | awk '{print $1/4}'
  done
}

# 2. 运行质控（分别处理S2和FL）
quality_filter ./S2_demux ./S2_clean "S2"   # S2输出：S2_PN_241208_1_filtered.fastq.gz
quality_filter ./FL_demux ./FL_clean "FL"   # FL输出：FL_PN_241208_1_filtered.fastq.gz

# 3. 生成质控报告（可选，查看整体质量）
NanoStat --fastq ./S2_clean/*.fastq.gz --outdir ./report/S2_qc --name S2_qc_report
NanoStat --fastq ./FL_clean/*.fastq.gz --outdir ./report/FL_qc --name FL_qc_report
