### 11_panel_map/2025.11.27_PIC/

#### 00_split_ldsc.sh
> [!NOTE]
> **使用软件**: bash
> **主要功能**: 计算多态性信息含量(PIC)值
> **输入文件**:
> - - [请手动补充]
> **输出文件**:
> - *outfile - 输出文件
> - *> - 输出文件

```bash
#!/bin/bash
mkdir -p ./intermediates/plink
# 输入文件路径
input_file="/public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/2025.11.17/11_panel_map/2025.11.27_PIC/test_ld_prune/ldscore/LD-1-660kb.l2.ldscore.gz"

# 输出目录
output_dir=./intermediates/ldscore

# 确保输出目录存在
mkdir -p "$output_dir"

# 解压并按第一列分割
zcat "$input_file" | awk -v outdir="$output_dir" '
NR==1 {
    header=$0
    next
}
{
    chr=$1
    outfile=outdir"/LD-"chr".l2.ldscore"
    
    if (!(chr in seen)) {
        print header > outfile
        seen[chr]=1
    }
    
    print $0 >> outfile
}
END {
    for (chr in seen) {
        system("gzip -f "outdir"/LD-"chr".l2.ldscore")
    }
}'

echo "文件拆分完成！"

```


---

### 11_panel_map/2025.11.27_PIC/

#### 01_PIC.sh
> [!NOTE]
> **使用软件**: plink
> **主要功能**: 计算每个SNP位点的最小等位基因频率(MAF)
> **输入文件**:
> - *.vcf.gz - 压缩VCF文件
> - *.bed - PLINK BED文件
> - *.map - 遗传图谱文件
> - *.{bed,bim,fam} - PLINK二进制文件
> **输出文件**:
> - *0.15 - 输出文件
> - *.txt - 文本文件
> - *0.16 - 输出文件
> - *.txt - 文本文件
> - *0.2 - 输出文件

```bash
#!/bin/bash
#SBATCH -N 1
#SBATCH -c 1
#SBATCH -p low
#SBATCH -o PIC_f.out
#SBATCH -e PIC_f.err
#SBATCH -J PIC_f

# 必须在conda普通环境运行
bcftools view -i 'ID=@/public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/2025.11.17/11_panel_map/2025.11.27_PIC/test_ld_prune/prune/test1.3.prune.in' /public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/2025.11.17/10_similarity/filter_site/merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.vcf.gz -o ./merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.prune1.3Mb_LD0.1.vcf.gz -O z

# 先生成.map文件
vcftools --gzvcf ./merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.prune1.3Mb_LD0.1.vcf.gz --plink --out merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.prune1.3Mb_LD0.1.vcf.gz
# 再生成.bed文件
plink --allow-no-sex --noweb --file ./merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.prune1.3Mb_LD0.1.vcf.gz --make-bed --out merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.prune1.3Mb_LD0.1.vcf.gz

# 计算每个位点的MAF
plink --bfile ./merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.prune1.3Mb_LD0.1.vcf.gz --freq --out merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.prune1.3Mb_LD0.1.vcf.gz

# 计算PIC值
python PIC_filter.py -i merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.prune1.3Mb_LD0.1.vcf.gz.frq -o ./ -p merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.prune1.3Mb_LD0.1.PIC

# 根据不同PIC阈值提取对应的SNP ID
awk -F',' '$4 > 0.15 {print $3}' merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.prune1.3Mb_LD0.1.PIC_final.csv > snpid_file.PIC0.15.prune_in.txt

awk -F',' '$4 > 0.16 {print $3}' merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.prune1.3Mb_LD0.1.PIC_final.csv > snpid_file.PIC0.16.prune_in.txt

awk -F',' '$4 > 0.2 {print $3}' merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.prune1.3Mb_LD0.1.PIC_final.csv > snpid_file.PIC0.2.prune_in.txt

mkdir -p ./intermediates/PIC/ 
# 按下划线分隔符分割文件，根据第一个字段输出到不同文件
awk -F'_' '{print > "./intermediates/PIC/"$1".PIC"}' snpid_file.PIC0.2.prune_in.txt
```


---

### 11_panel_map/2025.11.27_PIC/

#### 02_split_plink.sh
> [!NOTE]
> **使用软件**: bash
> **主要功能**: 计算多态性信息含量(PIC)值
> **输入文件**:
> - *.gz - 压缩VCF文件
> - *.vcf - VCF文件
> - *.{bed,bim,fam} - PLINK二进制文件
> **输出文件**:
> - *.out - 输出文件
> - *./intermediates/plink/${i} - 输出文件

```bash
#!/bin/bash
#SBATCH -N 1
#SBATCH -p low,big
#SBATCH -c 2
#SBATCH -o test.out
#SBATCH -e test.err
#SBATCH -J test
mkdir -p ./intermediates/plink
###########################################################
# 1. Data Preparation and Splitting
# 将站点ID文件按第一个字段分割成多个plink文件
###########################################################

# 按染色体分割PLINK二进制文件（chr1-chr12号染色体）
for i in {1..12}; do
    plink --bfile /public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/2025.11.17/10_similarity/filter_site/merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.vcf.gz \
        --chr $i \
        --make-bed \
        --out ./intermediates/plink/${i}
done
```


---

### 11_panel_map/2025.11.27_PIC/

#### 03_run_PIC.sh
> [!NOTE]
> **使用软件**: bash
> **主要功能**: 计算多态性信息含量(PIC)值
> **输入文件**:
> - *.gz - 压缩VCF文件
> - *.vcf - VCF文件
> - *.bim - PLINK BIM文件
> - *.map - 遗传图谱文件
> - *.P - ADMIXTURE等位基因频率
> **输出文件**:
> - *.out - 输出文件
> - *.out - 输出文件
> - *./intermediates/ldscore/LD-${i} - 输出文件
> - *.p" - 输出文件
> - *.p" - 输出文件

```bash
#!/bin/bash
#SBATCH -N 1
#SBATCH -p low,big
#SBATCH -c 2
#SBATCH -o test.out
#SBATCH -e test.err
#SBATCH -J test

# for i in {1..12}; do sbatch -N 1 -c 2 -p low,big -J ${i} -o ./log/${i}_%J.out -e ./log/${i}_%J.err 03_run_PIC.sh $i; done

# 必须进入conda ldsc环境运行,该环境是py2.7
###########################################################
# 0. Create Directory Structure
# 创建所有必需的中间目录
###########################################################

mkdir -p ./intermediates
mkdir -p ./intermediates/plink
mkdir -p ./intermediates/ldscore
mkdir -p ./intermediates/p


mkdir -p ./intermediates/prune_in
mkdir -p ./intermediates/separate
mkdir -p ./intermediates/clump
mkdir -p ./intermediates/reformat
mkdir -p ./intermediates/negative
mkdir -p ./intermediates/map



###########################################################
# 2. LD Score Calculation and Ordering
# 计算连锁不平衡（LD）分数并对SNP进行排序
###########################################################

# 使用LDSC工具计算LD分数（窗口大小1.0 Mb）人类的默认参数，可以根据物种调整
#python ../ldsc/ldsc.py \
#    --bfile ./intermediates/plink/${i} \
#    --ld-wind-bp 1000000 \
#    --out ./intermediates/ldscore/LD-${i} \
#    --l2 \
#    --yes-really

for i in {1..12};
do
# 根据LD分数对SNP进行排序
python ./src/06_order.py \
    -i "./intermediates/ldscore/LD-${i}.l2.ldscore" \
    -o "./intermediates/p/${i}.p"

###########################################################
# 3. LD-based Pruning
# 基于LD进行SNP修剪，去除高度相关的变异位点
###########################################################

# 执行LD修剪（窗口10kb，滑动步长50，r²阈值0.10）这是人类的默认参数，可以根据物种调整
#python ./src/07_prune.py \
#    --chrom "${i}" \
#    --int_dir "./intermediates/${i}" \
#    --prune_window 10000 \
#    --prune_slide 50 \
#    --prune_cutoff 0.10


# 将SNP分离为独立和依赖两组
python ./src/08_LD_separate.py \
    --ld "./intermediates/p/${i}.p" \
    --prune "./intermediates/PIC/${i}.PIC" \
    --out-in "./intermediates/separate/${i}_in.p" \
    --out-out "./intermediates/separate/${i}_out.p"

###########################################################
# 4. Clumping Analysis
# 对SNP进行聚类分析，识别独立的关联信号
###########################################################

# 准备clumping输入文件（r²阈值0.85，最大距离10kb）
#python ./src/09_clump.py \
#    --chrom "${i}" \
#    --int_dir "./" \
#    --clump_cutoff 0.85 \
#    --max_distance_clump 10000

# 或者使用PLINK执行clumping（r²阈值0.9，距离660kb）
plink --bfile ./intermediates/plink/${i} \
     --clump ./intermediates/separate/${i}_in.p ./intermediates/separate/${i}_out.p \
     --clump-index-first \
     --clump-p1 1.0 \
     --clump-p2 1.0 \
     --clump-r2 0.9 \
     --clump-kb 660 \
     --out ./intermediates/clump/${i}

###########################################################
# 5. Reformat Clumping Results
# 重新格式化clumping结果，生成最终的map文件
###########################################################

# 整合clumped文件、bim文件和vcf文件，生成优化的map文件
python ./src/10_reformat_clumps.py \
    -i ./intermediates/clump/${i}.clumped \
    -b ./intermediates/plink/${i}.bim \
    -v /public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/2025.11.17/10_similarity/indep-50-5-0.1/filter_site/merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.vcf.gz \
    -o ./intermediates/reformat/${i}.tmp.map \

###########################################################
# 6. Negative LD Detection
# 检测并标记负连锁不平衡的SNP对
###########################################################

# 检测负LD并输出到文本文件
#python ./src/11_detect_negative_LD.py \
#    -l "./intermediates/clump/${i}.clumped" \
#    -m "./intermediates/reformat/${i}.tmp.map" \
#    -o "./intermediates/negative/${i}_negative_LD.txt"

# 如果上一步没有生成负LD文件，-n的文件就用和-i的文件一样的
python ./src/12_switch_alleles.py \
    -i "./intermediates/reformat/${i}.tmp.map" \
    -n "./intermediates/reformat/${i}.tmp.map" \
    -o "./intermediates/map/${i}.map"
done

```


---

### 11_panel_map/2025.11.27_PIC/

#### 04_cat.sh
> [!NOTE]
> **使用软件**: bash
> **主要功能**: 计算多态性信息含量(PIC)值
> **输入文件**:
> - - [请手动补充]
> **输出文件**:
> - *.map - 遗传图谱文件

```bash
#!/bin/bash

cat ./header_eggplant.txt ./intermediates/map/{1..12}.map > eggplant.SL4.0.prune_in1.3.ldsc660kb.clump660kb.final.map

```


---

### 11_panel_map/2025.11.27_PIC/

#### 05_cook.sh
> [!NOTE]
> **使用软件**: bash
> **主要功能**: 数据格式转换和预处理
> **输入文件**:
> - *.vcf - VCF文件
> - *.map - 遗传图谱文件
> - *.P - ADMIXTURE等位基因频率
> - *.csv - CSV数据文件
> - *.txt - 文本文件
> **输出文件**:
> - *.txt - 文本文件
> - *.txt - 文本文件
> - *.txt - 文本文件
> - *.out - 输出文件
> - *.gz - 压缩VCF文件

```bash
#!/bin/bash
#SBATCH -N 1
#SBATCH -c 1
#SBATCH -p low
#SBATCH -o PIC_f.out
#SBATCH -e PIC_f.err
#SBATCH -J PIC_f

# 计算每个位点的MAF
#plink --bfile /public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/2025.11.17/10_similarity/filter_site/merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.vcf.gz --freq --out /public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/2025.11.17/10_similarity/filter_site/merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.vcf.gz


# 计算PIC值
#python PIC_filter.py -i /public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/2025.11.17/10_similarity/filter_site/merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.vcf.gz.frq -o ./ -p merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.PIC

grep -v "@" /public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/2025.11.17/11_panel_map/2025.11.27_PIC/eggplant.SL4.0.prune_in1.3.ldsc660kb.clump660kb.final.map | cut -f3 > fingerprint.map.snpid.PIC0.2.txt

CSV_FILE="merged_175eggplant.snp.filtered.miss0.02maf0.05MaxAll2MinAll2.vcf.recode.nochr0.indev_miss0.1.tag.final.withid.PIC_results.csv"
SNPID_FILE="fingerprint.map.snpid.PIC0.2.txt"

# 提取 MAF 列（跳过表头）
tail -n +2 "$CSV_FILE" | cut -d"," -f2,5 | \
grep -wFf "$SNPID_FILE" | awk '{print "chr"$1"\t"$2}' > maf.PIC0.2.filtered.txt

# 提取 PIC 列（跳过表头）
tail -n +2 "$CSV_FILE" | cut -d"," -f2,7 | \
grep -wFf "$SNPID_FILE" | awk '{print "chr"$1"\t"$2}' > pic.PIC0.2.filtered.txt
```


---

### 11_panel_map/2025.11.27_PIC/

#### PIC_filter.py
> [!NOTE]
> **使用软件**: python
> **主要功能**: 计算多态性信息含量(PIC)值
> **输入文件**:
> - [命令行参数] - 输入文件路径
> - *.csv - 数据文件
> **输出文件**:
> - *.csv - 输出文件

```python
import pandas as pd
import numpy as np
import os
import argparse
import sys

def calculate_pic_and_process(vcf_freq_file, output_dir=None, output_prefix="PIC_analysis"):
    """
    计算PIC值并进行后处理

    Parameters:
    vcf_freq_file: VCF频率文件路径
    output_dir: 输出目录，如果为None则使用输入文件所在目录
    output_prefix: 输出文件前缀
    """

    # 检查输入文件是否存在
    if not os.path.exists(vcf_freq_file):
        raise FileNotFoundError(f"输入文件不存在: {vcf_freq_file}")

    # 设置输出目录
    if output_dir is None:
        output_dir = os.path.dirname(os.path.abspath(vcf_freq_file))

    # 创建输出目录（如果不存在）
    os.makedirs(output_dir, exist_ok=True)

    print(f"输入文件: {vcf_freq_file}")
    print(f"输出目录: {output_dir}")

    try:
        # 读取VCF频率文件
        print("正在读取VCF频率文件...")
        frq = pd.read_csv(vcf_freq_file, delim_whitespace=True, header=0)
        print(f"成功读取 {len(frq)} 行数据")
        print(f"列名: {list(frq.columns)}")

        # 检查必要的列是否存在
        if 'MAF' not in frq.columns:
            raise ValueError("输入文件中未找到'MAF'列，请检查文件格式")

        # 计算PIC
        print("正在计算PIC值...")
        frq['PIC'] = 1 - frq['MAF']**2 - (1-frq['MAF'])**2 - 2*(frq['MAF']**2)*((1-frq['MAF'])**2)

        # 保存PIC结果
        pic_file = os.path.join(output_dir, f"{output_prefix}_results.csv")
        print(f"正在保存PIC结果到 {pic_file}...")
        frq.to_csv(pic_file, index=False)

        # 数据后处理
        print("正在进行数据后处理...")
        output_file = os.path.join(output_dir, f"{output_prefix}_final.csv")

        # 处理位置信息 - 从 "1_10894:G,A" 中提取 "10894"
        def extract_position(x):
            x_str = str(x)
            if ':' in x_str:
                # 从 "1_10894:G,A" 中提取 "10894"
                return x_str.split(':')[0].split('_')[-1]
            return x_str

        # 智能识别SNP ID列
        snpid_column = None
        possible_snp_columns = ['SNP', 'snpid', 'SNPID', 'ID', 'rsID', 'rs_id']
        
        for col_name in possible_snp_columns:
            if col_name in frq.columns:
                snpid_column = frq[col_name].astype(str)  # 保持原样，只转换为字符串
                print(f"✓ 找到SNP ID列: {col_name}")
                break
        
        # 如果没有找到专门的SNP ID列，使用第二列作为默认值
        if snpid_column is None:
            snpid_column = frq.iloc[:, 1].astype(str)  # 保持原样
            print(f"⚠ 未找到专门的SNP ID列，使用第二列作为SNP ID")

        # 创建最终结果 - 包含4列
        result_df = pd.DataFrame({
            'chr': 'chr' + frq.iloc[:, 0].astype(str),
            'position': frq.iloc[:, 1].apply(extract_position),
            'snpid': snpid_column,  # 保持完整格式 "1_10894:G,A"
            'value': frq['PIC']
        })

        # 手动写入 CSV，避免引号问题
        print(f"正在保存最终结果到 {output_file}...")
        with open(output_file, 'w') as f:
            f.write('chr,position,snpid,value\n')
            for _, row in result_df.iterrows():
                f.write(f"{row['chr']},{row['position']},{row['snpid']},{row['value']}\n")
        
        print(f"处理完成。最终输出已保存到 {output_file}")

        # 显示统计信息
        print(f"\n统计信息:")
        print(f"处理的SNP位点数: {len(result_df)}")
        print(f"PIC值范围: {result_df['value'].min():.4f} - {result_df['value'].max():.4f}")
        print(f"平均PIC值: {result_df['value'].mean():.4f}")
        
        # 显示前几行数据预览
        print(f"\n数据预览（前5行）:")
        print(result_df.head())

        return result_df, pic_file, output_file

    except Exception as e:
        print(f"处理过程中出现错误: {str(e)}")
        import traceback
        traceback.print_exc()
        sys.exit(1)

def main():
    """主函数，处理命令行参数"""
    parser = argparse.ArgumentParser(
        description='计算VCF文件的PIC值 (Polymorphism Information Content)',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
使用示例:
  python pic_calculator.py -i input.frq -o /path/to/output
  python pic_calculator.py -i input.frq -o /path/to/output -p my_analysis
  python pic_calculator.py --input input.frq --output-dir /path/to/output --prefix analysis_v1

输入文件格式要求:
  - 必须包含 MAF 列（次要等位基因频率）
  - 建议包含 SNP/snpid/ID 等列作为SNP标识符
  - 第一列为染色体编号
  - 第二列为位置信息
        """
    )

    parser.add_argument('-i', '--input',
                       required=True,
                       help='输入的VCF频率文件路径 (.frq文件)')

    parser.add_argument('-o', '--output-dir',
                       help='输出目录路径 (默认为输入文件所在目录)')

    parser.add_argument('-p', '--prefix',
                       default='PIC_analysis',
                       help='输出文件前缀 (默认: PIC_analysis)')

    parser.add_argument('-v', '--version',
                       action='version',
                       version='PIC Calculator v1.0')

    args = parser.parse_args()

    # 执行分析
    try:
        result_df, pic_file, output_file = calculate_pic_and_process(
            vcf_freq_file=args.input,
            output_dir=args.output_dir,
            output_prefix=args.prefix
        )

        print(f"\n✅ 分析完成!")
        print(f"📊 详细结果文件: {pic_file}")
        print(f"📋 最终结果文件: {output_file}")

    except KeyboardInterrupt:
        print("\n⚠️  用户中断了程序执行")
        sys.exit(1)
    except Exception as e:
        print(f"❌ 程序执行失败: {str(e)}")
        sys.exit(1)

if __name__ == "__main__":
    main()

```

---

### 12_lod/NO_PIC/

#### 02_cook.sh
> [!NOTE]
> **使用软件**: sed + awk
> **主要功能**: 将He值文件转换为BED格式用于窗口统计
> **输入文件**:
> - - [请手动补充]
> **输出文件**:
> - *0) - 输出文件
> - *.csv - CSV数据文件

```bash
#!/bin/bash

for i in {1..9}
do
awk -F'\t' 'BEGIN{OFS=","; print "Sample1,Sample2,LOD_SCORE"; skip=2} !/^#/ {if(skip>0) {skip--; next} print $12, $18, $5}' ./random${i}/project_crosscheck.eggplant.random${i}.txt > ./random${i}/eggplant_lod.PIC.random${i}.results.csv
done
```


---

### 12_lod/NO_PIC/NO_PIC/

#### 00_gatk_lod.sh
> [!NOTE]
> **使用软件**: bash
> **主要功能**: 计算多态性信息含量(PIC)值
> **输入文件**:
> - *.map - 遗传图谱文件
> - *.txt - 文本文件
> **输出文件**:
> - *.txt - 文本文件
> - *bam_files.eggplant.list - 输出文件
> - *.out - 输出文件

```bash
#!/bin/bash
#SBATCH -N 1
#SBATCH -c 8
#SBATCH -p arm
#SBATCH -o lod.out
#SBATCH -e lod.err
#SBATCH -J lod_eggNO

#cut -d ' ' -f2 sample_list.txt > sample_list1.txt
# 方法3: 使用 awk
#awk '{print "/public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/20250203_NewFilter/bam_nochr00/" $0 "_out.deduped.nochr00.bam"}' sample_list1.txt >  bam_files.eggplant.list 

gatk CrosscheckFingerprints \
  --INPUT bam_files.eggplant.list \
  --HAPLOTYPE_MAP /public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/2025.11.17/11_panel_map/NO_PIC/eggplant.SL4.0.prune_in1.3.ldsc660kb.clump660kb.final.map \
  --OUTPUT project_crosscheck.eggplant.txt \
  --MATRIX_OUTPUT crosscheck_matrix.eggplant.txt \
  --NUM_THREADS ${SLURM_CPUS_PER_TASK}

gatk ClusterCrosscheckMetrics \
    -I project_crosscheck.eggplant.txt \
    -O project_crosscheck.eggplant.clustered.txt

```


---

### 12_lod/NO_PIC/NO_PIC/

#### 01_cook.sh
> [!NOTE]
> **使用软件**: bash
> **主要功能**: 数据格式转换和预处理
> **输入文件**:
> - - [请手动补充]
> **输出文件**:
> - *0) - 输出文件
> - *.csv - CSV数据文件

```bash
#!/bin/bash

awk -F'\t' 'BEGIN{OFS=","; print "Sample1,Sample2,LOD_SCORE"; skip=2} !/^#/ {if(skip>0) {skip--; next} print $12, $18, $5}' ./project_crosscheck.eggplant.txt > eggplant_lod.noPIC.results.csv

```


---

### 12_lod/PIC/

#### 00_mkdir.sh
> [!NOTE]
> **使用软件**: bash
> **主要功能**: 创建目录结构或整理文件
> **输入文件**:
> - - [请手动补充]
> **输出文件**:
> - - [请手动补充]

```bash
#!/bin/bash

for i in 1 2 3 4 5 6 7 8 9
do
mkdir -p ./random${i}
done

```


---

### 12_lod/PIC/

#### 01_gatk_lod.sh
> [!NOTE]
> **使用软件**: bash
> **主要功能**: 计算多态性信息含量(PIC)值
> **输入文件**:
> - *.map - 遗传图谱文件
> - *.txt - 文本文件
> **输出文件**:
> - *.out - 输出文件

```bash
#!/bin/bash


#for i in {1..9}; do sbatch -N 1 -c 8 -p arm -J ${i} -o ./log/${i}_%J.out -e ./log/${i}_%J.err 01_gatk_lod.sh $i; done

gatk CrosscheckFingerprints \
  --INPUT /public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/20250203_NewFilter/bam_extract/bam_files.eggplant.random${1}.list \
  --HAPLOTYPE_MAP /public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/2025.11.17/11_panel_map/2025.11.27_PIC/eggplant.SL4.0.prune_in1.3.ldsc660kb.clump660kb.final.map \
  --OUTPUT ./random${1}/project_crosscheck.eggplant.random${1}.txt \
  --MATRIX_OUTPUT ./random${1}/crosscheck_matrix.eggplant.random${1}.txt \
  --NUM_THREADS ${SLURM_CPUS_PER_TASK}

gatk ClusterCrosscheckMetrics \
    -I ./random${1}/project_crosscheck.eggplant.random${1}.txt \
    -O ./random${1}/project_crosscheck.eggplant.clustered.random${1}.txt

```


---

### 12_lod/PIC/

#### 02_cook.sh
> [!NOTE]
> **使用软件**: sed + awk
> **主要功能**: 将He值文件转换为BED格式用于窗口统计
> **输入文件**:
> - - [请手动补充]
> **输出文件**:
> - *0) - 输出文件
> - *.csv - CSV数据文件

```bash
#!/bin/bash

for i in {1..9}
do
awk -F'\t' 'BEGIN{OFS=","; print "Sample1,Sample2,LOD_SCORE"; skip=2} !/^#/ {if(skip>0) {skip--; next} print $12, $18, $5}' ./random${i}/project_crosscheck.eggplant.random${i}.txt > ./random${i}/eggplant_lod.PIC.random${i}.results.csv
done
```


---

### 12_lod/PIC/PIC/

#### 00_gatk_lod.sh
> [!NOTE]
> **使用软件**: bash
> **主要功能**: 计算多态性信息含量(PIC)值
> **输入文件**:
> - *.map - 遗传图谱文件
> - *.txt - 文本文件
> **输出文件**:
> - *.txt - 文本文件
> - *bam_files.eggplant.list - 输出文件
> - *.out - 输出文件

```bash
#!/bin/bash
#SBATCH -N 1
#SBATCH -c 8
#SBATCH -p arm
#SBATCH -o lod.out
#SBATCH -e lod.err
#SBATCH -J lod_eggPIC

#cut -d ' ' -f2 sample_list.txt > sample_list1.txt
# 方法3: 使用 awk
#awk '{print "/public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/20250203_NewFilter/bam_nochr00/" $0 "_out.deduped.nochr00.bam"}' sample_list1.txt >  bam_files.eggplant.list 

gatk CrosscheckFingerprints \
  --INPUT bam_files.eggplant.list \
  --HAPLOTYPE_MAP /public/agis/changyuxiao_group/wanghaonan/01_GraduationProject/77_20250202_SM/2025.11.17/11_panel_map/2025.11.27_PIC/eggplant.SL4.0.prune_in1.3.ldsc660kb.clump660kb.final.map \
  --OUTPUT project_crosscheck.eggplant.txt \
  --MATRIX_OUTPUT crosscheck_matrix.eggplant.txt \
  --NUM_THREADS ${SLURM_CPUS_PER_TASK}

gatk ClusterCrosscheckMetrics \
    -I project_crosscheck.eggplant.txt \
    -O project_crosscheck.eggplant.clustered.txt

```


---

### 12_lod/PIC/PIC/

#### 01_cook.sh
> [!NOTE]
> **使用软件**: bash
> **主要功能**: 数据格式转换和预处理
> **输入文件**:
> - - [请手动补充]
> **输出文件**:
> - *0) - 输出文件
> - *.csv - CSV数据文件

```bash
#!/bin/bash

awk -F'\t' 'BEGIN{OFS=","; print "Sample1,Sample2,LOD_SCORE"; skip=2} !/^#/ {if(skip>0) {skip--; next} print $12, $18, $5}' ./project_crosscheck.eggplant.txt > eggplant_lod.PIC.results.csv

```


---