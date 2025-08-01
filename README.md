\# Non-Coding RNA Annotation Using Infernal



This repository documents how to identify and filter non-coding RNAs (ncRNAs) from wheat genome using \*\*Infernal v1.1.2\*\* and the \*\*Rfam.cm\*\* covariance model database.



---



\## Installation (Infernal v1.1.2)



```bash

\# Download and unpack Infernal

wget http://eddylab.org/infernal/infernal-1.1.2.tar.gz

tar -xzf infernal-1.1.2.tar.gz

cd infernal-1.1.2



\# Configure and install to custom directory

./configure --prefix=/home/firstname.lastname/infernal\_envs

make

make install



\# Add Infernal to PATH

echo 'export PATH=$PATH:/directory/where/you/saved/your/infernal-1.1.2/bin' >> ~/.bashrc

source ~/.bashrc



\# Verify installation

cmsearch -h

```



\### Prepare the Covariance Model Database

```bash

\# Compress the Rfam CM database

cmpress /home/firstname.lastname/infernal\_envs/Rfam.cm

```



---



\## Genome Scanning Using `cmscan`



Results saved in: `/directory/where/you/saved/your/infernal\_non\_coding\_regions/`

---



\### wheat



\*\*SLURM Job Script:\*\*



```bash

\#!/bin/bash

\#SBATCH -N 1

\#SBATCH -n 48

\#SBATCH -p atlas

\#SBATCH --mem=376GB

\#SBATCH -J infernal\_wheat

\#SBATCH --mail-user=firstname.lastname@ndsu.edu

\#SBATCH -A genolabswheatphg



cd /directory/where/you/saved/your/infernal\_envs/infernal-1.1.2

source ~/.bashrc



cmscan --cut\_ga --rfam --nohmmonly \\

&nbsp; --tblout /directory/where/you/saved/your/non\_coding\_regions/glenn\_results.tbl \\

&nbsp; --cpu 20 /home/firstname.lastname/infernal\_envs/Rfam.cm \\

&nbsp; /directory/where/you/saved/your/wheat\_pm\_v1.fasta \\

&nbsp; > /directory/where/you/saved/your/non\_coding\_regions/wheat\_infernal.out

```



\### Postprocessing:



```bash

cmscan --cut\_ga --rfam --nohmmonly \\

&nbsp; --tblout /directory/where/you/saved/your/non\_coding\_regions/wheat\_results.tbl \\

&nbsp; --cpu 20 /home/firstname.lastname/infernal\_envs/Rfam.cm \\

&nbsp; /directory/where/you/saved/your/Ruby/wheat\_pm\_v2.fasta \\

&nbsp; > /directory/where/you/saved/your/non\_coding\_regions/wheat\_infernal.out

```



```bash

awk '{print $1}' wheat\_results.tbl | sort | uniq



grep -E '5\_8S\_rRNA|5S\_rRNA|LSU\_rRNA\_eukarya|SSU\_rRNA\_eukarya|U1|U2|U3|U4|U5|U6|U6atac|snoR|SNORA|SNORD|snoZ|mir|MIR|Plant\_SRP|Plant\_U3|tRNA|tRNA-Sec' wheat\_results.tbl > filtered\_wheat\_non\_coding\_rna.tbl



awk '$16 <= 0.01' filtered\_wheat\_non\_coding\_rna.tbl > high\_confidence\_wheat\_ncrna.tbl



awk '{if ($8 < $9) {print $3 "\\t" $8 "\\t" $9} else {print $3 "\\t" $9 "\\t" $8}}' high\_confidence\_wheat\_ncrna.tbl > wheat\_ncrna.bed



\# Rename chr\* to ta\*

awk 'BEGIN{OFS="\\t"} {$1 = "ta" substr($1, 4); print}' wheat\_ncrna.bed > updated\_wheat\_ncrna.bed

```



---



\## Non-Coding RNA Density Calculation (100 kb windows)



```bash

awk -v bin\_size=100000 '

{

&nbsp;   start\_bin = int($2 / bin\_size) \* bin\_size

&nbsp;   end\_bin = int($3 / bin\_size) \* bin\_size

&nbsp;   for (bin = start\_bin; bin <= end\_bin; bin += bin\_size) {

&nbsp;       density\[$1]\[bin]++

&nbsp;   }

} 

END {

&nbsp;   for (chrom in density) {

&nbsp;       for (bin in density\[chrom]) {

&nbsp;           print chrom, bin, bin + bin\_size - 1, density\[chrom]\[bin]

&nbsp;       }

&nbsp;   }

}' updated\_wheat\_ncrna.bed | sort -k1,1 -k2,2n > x\_wheat\_ncrna.bed

```



---



\## Basic Summary Stats



```bash

\# Min and max ncRNA density

awk 'BEGIN {min = 1e12; max = -1e12} {if ($4 < min) min = $4; if ($4 > max) max = $4} END {print "Min:", min, "Max:", max}' x\_wheat\_ncrna.bed



\# Distribution of densities

awk '{count\[$4]++} END {for (num in count) print num, count\[num]}' x\_wheat\_ncrna.bed | sort -n



\# Total counts

grep -i "mir" high\_confidence\_wheat\_ncrna.tbl | wc -l

grep -i "sno" high\_confidence\_wheat\_ncrna.tbl | wc -l



\# miRNA per chromosome

grep -i "mir" high\_confidence\_wheat\_ncrna.tbl | awk '{count\[$3]++} END {for (chr in count) print chr, count\[chr]}'



\# snoRNA per chromosome

grep -i "sno" high\_confidence\_wheat\_ncrna.tbl | awk '{count\[$3]++} END {for (chr in count) print chr, count\[chr]}'



\# snRNA (U-series) per chromosome

grep -E "\\b(U1|U2|U4|U5|U6|U6atac|U11|U12)\\b" high\_confidence\_wheat\_ncrna.tbl | awk '{count\[$3]++} END {for (chr in count) print chr, count\[chr]}'

```



---



\## Output Summary



| File                             | Description                                    |

|----------------------------------|------------------------------------------------|

| `\*.tbl`                          | Raw Infernal output table                     |

| `filtered\_\*\_non\_coding\_rna.tbl` | Filtered by keyword (e.g., tRNA, miRNA, sno)  |

| `high\_confidence\_\*.tbl`         | E-value filtered (≤ 0.01)                     |

| `\*\_ncrna.bed`                   | BED format for plotting/analysis              |

| `x\_\*\_ncrna.bed`                 | Binned BED for density                        |



---



