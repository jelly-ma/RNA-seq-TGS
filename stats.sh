# 统计函数（同上）
stat_matches() {
  dir=$1
  unclassified=$(zcat $dir/unclassified.fastq.gz 2>/dev/null | wc -l | awk '{print $1/4}')
  classified=$(ls $dir/BC10-*.fastq.gz 2>/dev/null | xargs zcat 2>/dev/null | wc -l | awk '{print $1/4}')
  total=$((unclassified + classified))
  rate=$(echo "scale=2; $classified/$total*100" | bc)
  echo "方案 $dir：总读段=$total，匹配率=$rate%"
}

# 对比小样本结果
stat_matches "S2_demux"
#stat_matches "test_variable_region"
# ...（其他方案）
