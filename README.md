# CrashCourse-Phylogenomics2026

By Iker Irisarri and M. Eleonora Rossi

This hands-on course will introduce you to the awesomeness of phylogenomics.

You will learn the most fundamental steps in the phylogenomics pipeline, allowing you to go from a bunch of sequences from different species to a phylogenetic tree that represents how these species are related to each other in evolutionary terms.

The phylogenomics pipeline can become very complex, many additional steps might be included (particularly at the stage of dataset assembly!) and some analyses can take weeks to complete. Pipelines are modular, meaning they can (and should) be improved, as well as modified to the particular question at hand. Here, we will cover the basics of a phylogenomic pipeline: identification of homologs, multiple sequence alignment, alignment trimming, and phylogenetic inference with concatenation and coalescent methods.


## Objective and data


We will use a dataset [from this paper](https://academic.oup.com/sysbio/article/65/6/1057/2281640). The starting point is a subset of proteins obtained from genomes/transcriptomes for 23 species of vertebrates. We aim to reconstruct these species' phylogeny using concatenated and coalescent approaches. In practice, we are using a small subset of the genomes/transcriptomes of these species to speed up computations.

Let's start by cloning this repository. The starting data can be found in the `vertebrate_proteomes` folder.
You can either clone it or download it from the github page [here](https://github.com/MEleonoraRossi/CrashCourse-Phylogenomics2026).
```
# clone repository, data, and software
git clone https://github.com/MEleonoraRossi/CrashCourse-Phylogenomics2026.git
# untar intermediate results

tar zxf intermediate_results.tar.gz
# Download SeaView
wget https://doua.prabi.fr/software/seaview_data/seaview5.tgz
tar zxvf seaview5.tgz
```

Move the folder on Desktop, unzip it and you should have a folder called `Orthologous sequences`, `software` and a zipped folder called `intermediate results`. Unizip the `intermediate results`, you can see all the different steps run in this tutorial.

Due to time constraints we will not be able to run everything, however feel free to use this tutorial as a guideline for you phylogenomic study in the future.


**Normally, we will start from a set of 20 proteins from up to 23 species of vertebrates. You can find them in the folder `Orthogroup_Sequences`.**


## Inferring ortholog groups (optional)

If you want to know how we obtained the 20 groups of homologous proteins, there is no mystery. We started from a set of proteins annotated in 23 species of vertebrates, which you can access in `intermediate_results/0_Vertebrate_proteomes`

To identify homologs among all the proteins, we used [OrthoFinder](https://github.com/davidemms/OrthoFinder) with default parameters, just providing the folder containing the proteome files.

```
orthofinder -f vertebrate_proteomes
```

Look for Orthofinder's results in your `vertebrate_proteomes` folder. A bunch of interesting information is contained there. The Orthogroups can be found in `Orthogroup_Sequences`. Each file corresponds to one orthogroup ("gene") containing one sequence per species.

Let's check what the orthogroups look like.

<details>
  <summary>Need help?</summary>
  
```
e.g. more OG0000006.fa
```
</details>


You will see that sequences are named `Genus_species_GENE_XXXX`. To concatenate genes at a later stage, sequences of the same taxa need to have uniform names. IN your analyses you should remove the gene names once you are ready for concatenation, we normally rename oll the sequences just with `Genus_species`. 


**NOTE ABOUT ORTHOLOGY**: Ensuring orthology is a difficult issue and often using a tool like Orthofinder might not be enough. Paralogy is a tricky business! Research has shown (e.g. [here](https://www.nature.com/articles/s41559-017-0126) [here](https://academic.oup.com/sysbio/article/71/1/105/6275704?login=false) or [here](https://academic.oup.com/mbe/article/36/6/1344/5418531)) that including paralogs can bias the phylogenetic relationship and molecular clock estimates, particularly when the phylogenetic signal is weak. Paralogs should always be removed before phylogenetic inference. But identifying them can be difficult and time-consuming. One could build single-gene trees and look for sequences producing extremely long branches or clustering outside of the remaining sequences. [Automatic pipelines](https://github.com/fethalen/phylopypruner) also exist.


## Pre-alignment and quality filtering (optional)


Often, transcriptomes and genomes have stretches of erroneous, non-homologous amino acids or nucleotides, produced by sequencing errors, assembly errors, or errors in genome annotation. But until recently, these type of errors had been mostly ignored because no automatic tool could deal with them.

 [PREQUAL](https://academic.oup.com/bioinformatics/article/34/22/3929/5026659?login=true), a software that takes sets of (homologous) unaligned sequences and identifies sequence stretches (amino acids or codons) sharing no evidence of (residue) homology, which are then masked in the output. Note that homology can be invoked at the level of sequences as well as of residues (amino acids or nucleotides). 

Unfortunately PREQUAL has no windows build, and we will have to skip this however, here you have the commands to run it on your own dataset.

Running PREQUAL for each set orthogroup is easy:
```sh
for f in *fa; do prequal $f ; done
```
The filtered (masked) alignments are in `.filtered`, whereas `.prequal` contains relevant information such as the number of residues filtered.


## Multiple sequence alignment


The next step is to infer multiple sequence alignments from orthogroups. Multiple sequence alignments allow us to *propose* which amino acids/ nucleotides are homologous. A simple yet accurate tool is [MAFFT](https://mafft.cbrc.jp/alignment/server/).

We will align gene files separately using a for loop:


```sh

cd Orthogroup_Sequences/

for f in *fa; do mafft $f > $f.mafft; done
```


## Alignment trimming


Some gene regions (e.g., fast-evolving) are difficult to align and thus positional homology can be uncertain. It is unclear (i.e., problem-specific) whether trimming suspicious regions [improves](https://academic.oup.com/sysbio/article/56/4/564/1682121) or [worsens](https://academic.oup.com/sysbio/article/64/5/778/1685763) tree inference. However, gently trimming very incomplete positions (e.g. with >90% gaps) will speed up computation in the next steps without a significant loss of phylogenetic information.

To trim alignment positions we can use [Trimal](https://vicfero.github.io/trimal/), another really good software for trimming is [BMGE](https://gensoft.pasteur.fr/docs/BMGE/1.12/BMGE_doc.pdf) .


```

For Linux:
```sh
for f in *mafft; do java -jar ../software/BMGE.jar -i $f -t AA -of $f.bmge ; done

```

```sh
for a in *.mafft;

	do trimal -in $a -out $a.trim  -fasta -gappyout;

done
```

While diving into phylogenomic pipelines, it is always advisable to check a few intermediate results to ensure we are doing what we should be doing. Multiple sequence alignments can be visualized in [SeaView](http://doua.prabi.fr/software/seaview) or [AliView](https://github.com/AliView/AliView). Also, one could have a quick look at alignments using command line tools (`less -S`).


## Concatenate alignment (optional)


To infer our phylogenomic tree we need to concatenate the trimmed single-gene alignments we generated. There are many tools that you can use for this step (e.g [concat_fasta.pl](https://github.com/santiagosnchez/concat_fasta) or [catsequences](https://github.com/ChrisCreevey/catsequences)). Here, we will use [FASconCAT](https://github.com/PatrickKueck/FASconCAT-G), which will read in all `\*.fas` `\*.phy` or `\*.nex` files in the working directory and concatenate them (in random order).

The command to run FASconCAT is:
```
for f in *bmge; do mv $f $f.fas; done
mkdir concatenation/
mv *bmge.fas concatenation/

cd concatenation/
perl ~/Desktop/software/FASconCAT-G_v1.04.pl -l -s
```

However, to avoid running into problems, you will find the concatenated matrix in the `intermediate_results/5_concatenation` folder.


Look at the matrix, is your concatenated file what you expected? It should contain 23 taxa and 21 genes. You might check the concatenation (`FcC_supermatrix.fas`) and the file containing the coordinates for gene boundaries (`FcC_supermatrix_partition.txt`). Looking good? Then your concatenated dataset is ready to rock!!

Copy it into the folder you are running you analysis, it's time to infer your first tree!!

## Concatenation: Maximum likelihood


One of the most common approaches in phylogenomics is gene concatenation: the signal from multiple genes is "pooled" together with the aim of increasing resolution power. This method is best when among-gene discordance is low.

We will use [IQTREE](http://www.iqtree.org/), an efficient and accurate software for maximum likelihood analysis. Another great alternative is [RAxML](https://github.com/stamatak/standard-RAxML). The most simple analysis is to treat the concatenated dataset as a single homogeneous entity. We need to provide the number of threads to use (`-nt 1`) input alignment (`-s`), tell IQTREE to select the best-fit evolutionary model with BIC (`-m TEST -merit BIC -msub nuclear`) and ask for branch support measures such as non-parametric bootstrapping and approximate likelihood ratio test (`-bb 1000 -alrt 1000 -bnni`):

We are going to start now from the intermediate results folder.

```sh

cd ../intermediate_results/5_Concatenation
```

```
iqtree -s FcC_supermatrix.fas -m TEST -msub nuclear -bb 1000 -alrt 1000 -nt AUTO -bnni -pre unpartitioned
```

A more sophisticated approach would be to perform a partitioned maximum likelihood analysis, where different genes (or other data partitions) are allowed to have different evolutionary models. This should provide a better fit to the data but will increase the number of parameters too. To launch this analysis we need to provide a file containing the coordinates of the partitions (`-p`) and we can ask IQTREE to select the best-fit models for each partition, in this case, according to AICc (more suitable for shorter alignments).

You do not need to run this command now, it's just to show you how to do a partitioned analyses.
```
iqtree -s FcC_supermatrix.fas -p FcC_supermatrix_partition.txt -m TEST -msub nuclear -merit AICc -bb 1000 -alrt 1000 -nt AUTO -bnni -pre partitioned
```

Congratulations!! If everything went well, you should get your maximum likelihood estimation of the vertebrate phylogeny (`.treefile`)! Looking into the file you will see a tree in parenthetical (newick) format. See below how to create a graphical representation of your tree.


## Coalescence analysis


An alternative to concatenation is to use a multispecies coalescent approach. Unlike maximum likelihood, coalescent methods account for incomplete lineage sorting (ILS; an expected outcome of evolving populations). These methods are particularly useful when we expect high levels of ILS, e.g. when speciation events are rapid and leave little time for allele coalescence.

We will use [ASTRAL](https://github.com/smirarab/ASTRAL), a widely used tool that scales up well to phylogenomic datasets. It takes a set of gene trees as input and will generate the coalescent "species tree". ASTRAL assumes that gene trees are estimated without error.

Thus, before running ASTRAL, we will need to estimate individual gene trees. This can be easily done by calling IQTREE in a for loop. However, it will take too long to run now

```
for f in *bmge.fas; do iqtree  -s $f -m TEST -msub nuclear -merit AICc -nt AUTO; done
```

After all gene trees are inferred, we should put them all into a single file:

```
cat *bmge.fas.treefile > my_gene_trees.tre
```
**Run from here** 

Go to the `intermediate_results/7_ASTRAL` and copy wherever you want to run the analysis the `my_gene_trees.tre` file. This is your input file, you can look at it, you will see that there is a list of each single gene tree we have inferred for each ortholog.
Question: Can you tell me which is the character that define the end of a tree?

Now running ASTRAL is trivial, providing the input file with the gene trees and the desired output file name:

```
astral-pro3 -o Coalescent.tre my_gene_trees.tre 2> out.log
```

Congratulations!! You just got your coalescent species tree!! Is it different from the concatenated maximum likelihood trees? 

Let's look at it.
## Tree visualization


Trees are just text files representing relationships with parentheses; did you see that already? But it is more practical to plot them as a graph, for which we can use tools such as [iTOL](https://itol.embl.de), [FigTree](https://github.com/rambaut/figtree/releases), [TreeViewer](https://treeviewer.org/), [iroki](https://www.iroki.net/), or R (e.g. [ggtree](https://bioconductor.org/packages/release/bioc/html/ggtree.html), [phytools](http://www.phytools.org/); see provided R code).

Upload your trees to iTOL. Trees need to be rooted with an outgroup. Click in the branch of *Callorhinchus milii* and the select "Tree Structure/Reroot the tree here". Branch support values can be shown under the "Advanced" menu. The tree can be modified in many other ways, and finally, a graphical tree can be exported. Similar options are available in FigTree.

[Well done!](https://media.giphy.com/media/wux5AMYo8zHgc/giphy.gif)


## Software links

* Orthofinder (https://github.com/davidemms/OrthoFinder)
* PREQUAL (https://github.com/simonwhelan/prequal)
* MAFFT (https://mafft.cbrc.jp/alignment/software/source.html)
* TrimAL (https://vicfero.github.io/trimal/)
* FASTCONCAT (https://github.com/PatrickKueck/FASconCAT-G)
* IQTREE (http://www.iqtree.org/)
* Phylobayes (https://github.com/bayesiancook/phylobayes/tree/master)
* ASTRAL (https://github.com/smirarab/ASTRAL)
* FIGTree V1.4.4 (https://github.com/rambaut/figtree/releases) 
* TreeViewer (https://treeviewer.org/)
* iTOL (https://itol.embl.de/)
* SeaView (https://doua.prabi.fr/software/seaview_data/seaview5-64.tgz)
  
