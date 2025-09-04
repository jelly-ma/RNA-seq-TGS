#!/bin/bash

# 输入文件路径（包含BC10-1 XXXX YYY ZZZZ格式的内容）
INPUT="barcode_raw.txt"
# 输出的FASTA文件路径
OUTPUT="barcodes_variable.fasta"

# 提取可变区域（假设YYY是每行的第3个字段）
awk '
{
    # 按空格或制表符分割行内容
    split($0, parts, /[ \t]+/)
    
    # 生成FASTA的ID行（添加>符号）
    print ">" parts[1]
    
    # 提取第3个字段作为可变区域序列
    print parts[3]
}
' "$INPUT" > "$OUTPUT"

# 显示处理结果
echo "处理完成，已生成FASTA文件：$OUTPUT"
echo "前3条记录预览："
head -n 6 "$OUTPUT"  # 每个Barcode占2行，6行对应3条记录

