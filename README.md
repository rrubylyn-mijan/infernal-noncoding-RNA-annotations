# Non-Coding RNA Annotation Using Infernal

This repository documents how to identify and filter non-coding RNAs (ncRNAs) from the wheat genome using **Infernal v1.1.2** and the **Rfam.cm** covariance model database.

---

## Installation (Infernal v1.1.2)

```bash
# Download and unpack Infernal
wget http://eddylab.org/infernal/infernal-1.1.2.tar.gz
tar -xzf infernal-1.1.2.tar.gz
cd infernal-1.1.2

# Configure and install to custom directory
./configure --prefix=/home/firstname.lastname/infernal_envs
make
make install

# Add Infernal to PATH
echo 'export PATH=$PATH:/directory/where/you/saved/your/infernal-1.1.2/bin' >> ~/.bashrc
source ~/.bashrc

# Verify installation
cmsearch -h

# Compress the Rfam CM database
cmpress /home/firstname.lastname/infernal_envs/Rfam.cm
```

# Genome Scanning Using cmscan
## Wheat

```bash
#!/bin/bash
#SBATCH -N 1
#SBATCH -n 48
#SBATCH -p atlas
#SBATCH --mem=376GB
#SBATCH -J infernal_wheat
#SBATCH --mail-user=firstname.lastname@ndsu.edu
#SBATCH -A genolabswheatphg

cd /directory/where/you/saved/your/infernal_envs/infernal-1.1.2/bin
source ~/.bashrc

./cmscan --cut_ga --rfam --nohmmonly \
  --tblout /directory/where/you/saved/your/non_coding_regions/glenn_results.tbl \
  --cpu 20 /home/firstname.lastname/infernal_envs/Rfam.cm \
  /directory/where/you/saved/your/wheat_pm_v1.fasta \
  > /directory/where/you/saved/your/non_coding_regions/wheat_infernal.out
```

# Postprocessing

```bash
cmscan --cut_ga --rfam --nohmmonly \
  --tblout /directory/where/you/saved/your/non_coding_regions/wheat_results.tbl \
  --cpu 20 /home/firstname.lastname/infernal_envs/Rfam.cm \
  /directory/where/you/saved/your/Ruby/wheat_pm_v2.fasta \
  > /directory/where/you/saved/your/non_coding_regions/wheat_infernal.out

awk '{print $1}' wheat_results.tbl | sort | uniq

grep -E '5_8S_rRNA|5S_rRNA|LSU_rRNA_eukarya|SSU_rRNA_eukarya|U1|U2|U3|U4|U5|U6|U6atac|snoR|SNORA|SNORD|snoZ|mir|MIR|Plant_SRP|Plant_U3|tRNA|tRNA-Sec' wheat_results.tbl > filtered_wheat_non_coding_rna.tbl

awk '$16 <= 0.01' filtered_wheat_non_coding_rna.tbl > high_confidence_wheat_ncrna.tbl

awk '{if ($8 < $9) {print $3 "\t" $8 "\t" $9} else {print $3 "\t" $9 "\t" $8}}' high_confidence_wheat_ncrna.tbl > wheat_ncrna.bed

# Rename chr* to ta*
awk 'BEGIN{OFS="\t"} {$1 = "ta" substr($1, 4); print}' wheat_ncrna.bed > updated_wheat_ncrna.bed
```

# Non-Coding RNA Density Calculation (100 kb windows)

```bash
awk -v bin_size=100000 '
{
    start_bin = int($2 / bin_size) * bin_size
    end_bin = int($3 / bin_size) * bin_size
    for (bin = start_bin; bin <= end_bin; bin += bin_size) {
        density[$1][bin]++
    }
}
END {
    for (chrom in density) {
        for (bin in density[chrom]) {
            print chrom, bin, bin + bin_size - 1, density[chrom][bin]
        }
    }
}' updated_wheat_ncrna.bed | sort -k1,1 -k2,2n > x_wheat_ncrna.bed
```

# Basic Summary Stats

```bash
# Min and max ncRNA density
awk 'BEGIN {min = 1e12; max = -1e12} {if ($4 < min) min = $4; if ($4 > max) max = $4} END {print "Min:", min, "Max:", max}' x_wheat_ncrna.bed

# Distribution of densities
awk '{count[$4]++} END {for (num in count) print num, count[num]}' x_wheat_ncrna.bed | sort -n

# Total counts
grep -i "mir" high_confidence_wheat_ncrna.tbl | wc -l
grep -i "sno" high_confidence_wheat_ncrna.tbl | wc -l

# miRNA per chromosome
grep -i "mir" high_confidence_wheat_ncrna.tbl | awk '{count[$3]++} END {for (chr in count) print chr, count[chr]}'

# snoRNA per chromosome
grep -i "sno" high_confidence_wheat_ncrna.tbl | awk '{count[$3]++} END {for (chr in count) print chr, count[chr]}'

# snRNA (U-series) per chromosome
grep -E "\b(U1|U2|U4|U5|U6|U6atac|U11|U12)\b" high_confidence_wheat_ncrna.tbl | awk '{count[$3]++} END {for (chr in count) print chr, count[chr]}'
```

Maintainer:
Ruby Mijan
