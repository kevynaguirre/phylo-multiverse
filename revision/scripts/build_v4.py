"""Build manuscript v4 (response to Reviewer 2) from IJMS v3, all changes highlighted in yellow.
Usage: python3 build_v4.py <v3.docx> <out.docx> <pending.json>
pending.json fills the ⟦KEY⟧ tokens for results that were still running when the text was drafted."""
import sys, json, re, copy
import docx
from docx.oxml.ns import qn
sys.path.insert(0, "/mnt/project-files/multiverso/revision/scripts")
from docx_hl import replace, append, insert_after, para_text, _highlight, _runs, _set_text, _text

SRC, OUT, PEND = sys.argv[1:4]
PH = json.load(open(PEND))


def F(s):
    def sub(m):
        k = m.group(1)
        if k not in PH:
            raise KeyError(f"pending value missing: {k}")
        return str(PH[k])
    s = re.sub(r"⟦(\w+)⟧", sub, s)
    return renum(s)


def renum(s):
    """Supplementary tables S2 and S3 were withdrawn; S4-S12 become S2-S10."""
    def r(m):
        n = int(m.group(1))
        if n in (2, 3):
            raise ValueError(f"reference to withdrawn Table S{n}: {s[:80]!r}")
        return f"S{n - 2}" if n >= 4 else m.group(0)
    return re.sub(r"(?<![A-Za-z0-9])S(\d{1,2})(?![0-9])", r, s)


d = docx.Document(SRC)
T = d.tables
# Paragraph anchors: indices below refer to IJMS v3; the target (editor's formatted file) is matched by text.
V3 = docx.Document("/mnt/project-files/multiverso/manuscript/phylo_multiverse_IJMS_v3.docx").paragraphs


def _norm(x):
    return " ".join(x.split())


class _Map:
    cache = {}

    def __getitem__(self, i):
        if i in self.cache:
            return self.cache[i]
        key = _norm(V3[i].text)[:70]
        hits = [p for p in d.paragraphs if _norm(p.text).startswith(key)]
        if len(hits) != 1:
            raise ValueError(f"anchor for v3 paragraph {i} matched {len(hits)}: {key!r}")
        self.cache[i] = hits[0]
        return hits[0]


P = _Map()


def R(i, old, new, occ=0):
    replace(P[i], F(old), F(new), occ)


def A(i, text):
    append(P[i], F(text))


def INS(i, text, style_from=None):
    return insert_after(P[i], F(text), style_from=style_from)


def cell_replace(t, r, c, old, new):
    cell = T[t].rows[r].cells[c]
    for par in cell.paragraphs:
        if F(old) in para_text(par):
            replace(par, F(old), F(new)); return
    raise ValueError(f"cell text not found: {old!r} in {cell.text!r}")



# ---------------------------------------------------------------- Abstract
R(9, "when each criterion was represented by six independent locus subsamples, orthology explained 0.9% of the variance (p = 0.95) and the locus subsample 59.5%",
  "when each criterion was represented by ten independent locus subsamples, orthology explained 1.5% of the variance (p = 0.81; 95% confidence interval 0–14%) and the locus subsample 58.8%")
R(9, "(mean 52%)", "(mean 50%)")
R(9, "The 180 trees collapsed onto eight topologies, with variation concentrated in three nodes. Variance partitioning attributed 49.9% of topological variance to the orthology criterion, 30.4% to the species-tree method and almost none to alignment or trimming.",
  "The 180 trees collapsed onto 19 topologies, with variation concentrated in four nodes. Variance partitioning attributed 32.6% of topological variance to the orthology criterion, 5.5% to the species-tree method and model, 3.7% to trimming and almost none to alignment.")
R(9, "(Spearman ρ = 0.66–0.80)", "(Spearman ρ = 0.69–0.86)")
R(9, "with complete locus pools all eight trees were identical", "with complete locus pools ⟦ABS_FULL⟧")

# ---------------------------------------------------------------- 2.1 Experiment 1
R(22, "ranged from 15,781 to 50,457 aligned amino acid positions", "ranged from 15,781 to 59,376 aligned amino acid positions")
R(22, "median lengths were 45,891 positions without trimming, 36,600 with ClipKIT, 23,116 with trimAl gappyout and 16,504 with BMGE", "median lengths were 50,323 positions without trimming, 39,729 with ClipKIT, 25,581 with trimAl gappyout and 17,387 with BMGE")
R(22, "Q.yeast for 1,487 of 1,800 gene trees (82.6%), followed by LG (224), Q.pfam (64) and WAG (25)", "Q.yeast for 1,490 of 1,800 gene trees (82.8%), followed by LG (207), Q.pfam (72) and WAG (31)")
R(23, "collapsed onto only eight distinct topologies", "collapsed onto only 19 distinct topologies")
R(23, "was 0.052 (maximum 0.20), and 67 pipelines (37%) recovered", "was 0.056 (maximum 0.25), and 77 pipelines (43%) recovered")
R(23, "16 were recovered by every pipeline and one by 99% of pipelines", "15 were recovered by every pipeline and one by 98% of pipelines")
R(23, "concentrated in three nodes, hereafter N1–N3, each with two alternative resolutions labelled a and b (Table 2).", "concentrated in four nodes, hereafter N1–N4, with alternative resolutions labelled a, b and, for N1, c (Table 2).")
R(25, "of the three nodes whose decision-sensitivity index", "of the four nodes whose decision-sensitivity index")
R(25, "N1b, CUG-Ser2 sister to CUG-Ser1, Pichiaceae and CUG-Ala;", "N1b, CUG-Ser2 sister to CUG-Ser1, Pichiaceae and CUG-Ala; N1c, CUG-Ser2 sister to both groups;")
R(25, "N3b, Lachancea + Saccharomyces + Nakaseomyces.", "N3b, Lachancea + Saccharomyces + Nakaseomyces; N4a and N4b, Eremothecium sister to Kluyveromyces or to Lachancea.")
R(26, "jointly explained 80.9% of the variance", "jointly explained 42.5% of the variance")
R(26, "The orthology criterion explained 49.9% (p = 0.001) and the species-tree method and model explained 30.4% (p = 0.001), whereas the trimming strategy (0.4%, p = 0.40) and the aligner (0.2%, p = 0.50) had no detectable effect.",
  "The orthology criterion explained 32.6% (p = 0.001), the species-tree method and model 5.5% (p = 0.002) and the trimming strategy 3.7% (p = 0.002), whereas the aligner (0.6%, p = 0.50) had no detectable effect; most of the remaining explained variance was due to interactions of orthology with the species-tree stage (5.8%) and with trimming (5.1%). These conclusions did not depend on the distance measure: with √nRF, which unlike nRF is Euclidean (Section 4.7), orthology explained 32.5%, the species-tree stage 10.8%, trimming 2.3% and the aligner 1.2% (p = 0.02) (Table S4).")
R(26, "recovering the majority topology in 83–100% of pipelines with OrthoFinder loci, whereas ASTRAL recovered it in 0–17% of pipelines (Figure 3B).", "recovering the majority topology in 75–100% of pipelines with OrthoFinder loci, whereas ASTRAL recovered it in 0–33% of pipelines (Figure 3B).")
A(26, " The species-tree effect was mainly an effect of the method rather than of the model: in the subset crossing concatenation and ASTRAL with the two models used by both (LG+G4 and ModelFinder), the method explained 3.2% of topological variance (p = 0.001; 8.5% with √nRF) and the model 1.1% (p = 0.03), and among the three concatenation models the model explained 0.5% (p = 0.22) (Table S5).")
R(29, "The three nodes with a decision-sensitivity index (DSI, the proportion of pipelines that did not recover a clade; Section 4.7) greater than zero each depended predominantly on a different decision (Table 2; Figure 2).",
  "The four nodes with a decision-sensitivity index (DSI, the proportion of pipelines that did not recover a clade; Section 4.7) greater than zero depended predominantly on the orthology criterion or on the species-tree method (Table 2; Figure 2).")
R(29, "In 69% of pipelines (N1a), Ascoidea and Saccharomycopsis were sister to the clade formed by Saccharomycetaceae, Hanseniaspora and Wickerhamomyces; in the remaining 31% (N1b), they were sister to the clade formed by the CUG-Ser1 clade, Pichiaceae and Pachysolen. This node appeared to be determined by the orthology criterion (effect size 0.92): N1b was recovered by 92% of pipelines using BUSCO loci and by none using OrthoFinder loci, irrespective of aligner, trimming, model or species-tree method. Both arrangements received similar local posterior probabilities in the ASTRAL trees that recovered them (mean 0.76 for N1a and 0.78 for N1b).",
  "In 61% of pipelines (N1a), Ascoidea and Saccharomycopsis were sister to the clade formed by Saccharomycetaceae, Hanseniaspora and Wickerhamomyces; in 32% (N1b), they were sister to the clade formed by the CUG-Ser1 clade, Pichiaceae and Pachysolen; and in 7% (N1c), they were sister to both groups together. This node appeared to be determined by the orthology criterion (effect size 0.92): N1b was recovered by 92% of pipelines using BUSCO loci and by 0–5% of those using OrthoFinder loci, largely irrespective of aligner, trimming, model or species-tree method, whereas N1c appeared mainly with relaxed OrthoFinder loci (18% of these pipelines), most often after BMGE trimming. The two main arrangements received moderate local posterior probabilities in the ASTRAL trees that recovered them (mean 0.58 for N1a and 0.73 for N1b).")
R(29, "Nadsonia fulvescens was sister to Yarrowia lipolytica in 66% of pipelines (N2a) and to Sugiyamaella lignohabitans in 34% (N2b). This node depended on the species-tree method (effect size 0.72): concatenation recovered N2a in 94% of pipelines under each of the three models, whereas ASTRAL recovered N2b in 75% (LG+G4) and 78% (ModelFinder) of pipelines.",
  "Nadsonia fulvescens was sister to Yarrowia lipolytica in 91% of pipelines (N2a) and to Sugiyamaella lignohabitans in 9% (N2b). This node depended on the species-tree method (effect size 0.28): concatenation recovered N2a in every pipeline, whereas ASTRAL recovered N2b in 19% (LG+G4) and 28% (ModelFinder) of pipelines.")
R(29, "the alternative, Lachancea grouping with Saccharomyces and Nakaseomyces (N3b), appeared in 7%, mostly in ASTRAL analyses with ModelFinder gene trees (22%) and with the relaxed OrthoFinder loci (18%).",
  "the alternative, Lachancea grouping with Saccharomyces and Nakaseomyces (N3b), appeared in 8%, only in ASTRAL analyses, mostly with ModelFinder gene trees (31%) and with the strict OrthoFinder loci (17%). N4, relationships within N3a. Eremothecium was sister to Kluyveromyces in 86% of pipelines (N4a) and to Lachancea in 13% (N4b). N4b was never recovered by concatenation or with BUSCO loci, and appeared in 42% (LG+G4) and 25% (ModelFinder) of ASTRAL pipelines (species-tree method effect size 0.42).")

# ---------------------------------------------------------------- 2.2 Experiment 2
R(32, "The 180 trees of Experiment 2 showed a similar overall level of variation (10 topologies; mean nRF 0.043, maximum 0.25)",
  "The 300 trees of Experiment 2 showed a similar overall level of variation (14 topologies; mean nRF 0.055, maximum 0.25)")
R(32, "The orthology criterion explained 0.9% of topological variance (nested pseudo-F = 0.11, p = 0.95), whereas the locus subsample within criterion explained 59.5% (p = 0.001). The species-tree method had no detectable main effect (partial R2 ≈ 0, p = 1.0), nor did trimming (p = 0.83). Instead, 33.9% of the variance",
  "The orthology criterion explained 1.5% of topological variance (nested pseudo-F = 0.36, p = 0.81; 95% cluster-bootstrap confidence interval 0–14%), whereas the locus subsample within criterion explained 58.8% (95% CI 41–67%; p = 0.001). Trimming had no detectable effect (0.01%, p = 0.62). The species-tree method had a small main effect when tested against its interaction with the subsample (5.2%, p = 0.002; 9.0% with √nRF), of which 4.1% was due to the method and 0.5% to the model (Table S5). Most of the method-related variation, however, depended on the subsample: 31.0% of the variance")
R(32, "(mean nRF 0.039) than trees inferred from different subsamples of the same criterion (0.044).",
  "(mean nRF 0.050) than trees inferred from different subsamples of the same criterion (0.053). All these results were similar with √nRF, the Lingoes-corrected nRF and the binary bipartition matrix (Tables S4 and S6).")
# power + pools: new paragraph after 32
p32b = INS(32, "The absence of a detectable orthology effect does not show that orthology has no effect. In a power simulation based on the observed subsamples (Section 4.7), the nested test with ten subsamples per criterion detected an orthology effect explaining about 10% of topological variance with 80% power, and an effect of the size estimated in Experiment 1 in every simulation; with six subsamples, as in the original design, 80% power was reached only at about 17% (Table S7). Smaller effects of orthology on the topology therefore cannot be excluded. The loci of the three criteria were also similar in phylogenetic informativeness (Table S8): median alignment length (646–705 positions) and the proportion of parsimony-informative sites (53–54%) did not differ among criteria (Kruskal–Wallis p ≥ 0.14), whereas relaxed OrthoFinder loci had slightly more missing data, were more divergent (median p-distance 0.56 versus 0.53) and compositionally heterogeneous (relative composition variability 0.19 versus 0.17), and were slightly more discordant with the complete-pool tree (median nRF 0.50 versus 0.45–0.47). None of these properties, averaged over the loci of a subsample, predicted which resolution of the CUG-Ser2 node the subsample supported (|Spearman ρ| ≤ 0.19, p ≥ 0.32; Table S8).")

# Figure 4 caption
R(34, "with six independent 50-locus subsamples per criterion", "with ten independent 50-locus subsamples per criterion")
R(34, "(nested pseudo-F, p = 0.95)", "(nested pseudo-F, p = 0.81)")
R(34, "(blue; six analyses, one per subsample index)", "(blue; ten analyses, one per subsample index)")
R(34, "(grey; 60 null comparisons)", "(grey; 360 null comparisons)")
R(34, "Subsample 1 of BUSCO is the sample used in Experiment 1.", "Subsample 1 of each criterion is the sample used in Experiment 1.")
R(34, "dashed lines show the mean over the six subsamples of each criterion (73–77%), the values reported in Table 2.",
  "the mean over the ten subsamples of each criterion (66–72%) is reported in Table 2.")

R(35, "ranged from 18.5% to 78.5%", "ranged from 14.7% to 78.5%")
R(35, "(mean 51.8%, range 6–100%), and 58% of these 60 null comparisons", "(mean 49.7%, range 6–100%), and 79% of these 360 null comparisons")
R(35, "The 49.9% estimated in Experiment 1 is therefore what locus sampling alone would be expected to produce.", "The 32.6% estimated in Experiment 1 is therefore well within what locus sampling alone would be expected to produce.")

R(36, "N1a was recovered by 73–77% of pipelines within each criterion (orthology effect size 0.03). In every criterion, one subsample yielded N1b under all methods, and one or two further subsamples yielded N1b under ASTRAL only. The BUSCO subsample shared with Experiment 1 again yielded N1b, whereas the other five BUSCO subsamples mostly recovered N1a.",
  "N1a was recovered by 66–72% of pipelines within each criterion (orthology effect size 0.06). In every criterion, two or three subsamples yielded N1b under all or most methods, and two or three further subsamples yielded N1b under ASTRAL only. The BUSCO subsample shared with Experiment 1 again yielded N1b, whereas most of the other nine BUSCO subsamples recovered N1a.")
R(36, "The position of Nadsonia remained method-dependent, but less so than in Experiment 1: N2a was recovered by 94% of concatenation pipelines and 74% of ASTRAL pipelines (compared with 94% and 22–25% in Experiment 1)",
  "The position of Nadsonia remained method-dependent: N2a was recovered by 91% of concatenation pipelines and 60% of ASTRAL pipelines (compared with 100% and 72–81% in Experiment 1)")
R(36, "N3a was recovered by 97% of pipelines (all concatenation pipelines and 92% of ASTRAL pipelines).",
  "N3a was recovered by 91% of pipelines (96% of concatenation and 85% of ASTRAL pipelines), and N4a by 91% (all concatenation and 78% of ASTRAL pipelines).")
A(36, " Decomposing the presence or absence of each clade across the 300 trees (Section 4.7; Table S9) showed that 70% of the variation at N1 was attributable to locus sampling (criterion and subsample), 4% to analytical decisions and 26% to their interaction. For N2, the corresponding shares were 51%, 15% and 32%; for N3, 49%, 6% and 37%; and for N4, 22%, 15% and 56%. The nodes whose resolution differed between methods therefore depended on which loci were analysed, either directly or through the interaction with the method.")

INS(36, "⟦RES_STD⟧")

# ---------------------------------------------------------------- 2.3 Experiment 3
R(38, "(≤ 5.6%, p ≥ 0.52)", "(≤ 5.6%, p ≥ 0.59)")
R(38, "With the complete locus pools, all eight complete-pool trees were identical, regardless of orthology criterion, species-tree method or gene-tree model, and matched the majority-rule tree of Experiment 1, including N1a, N2a and N3a.",
  "⟦EXP3_FULL⟧")
INS(38, "⟦EXP3_OVERLAP⟧")
R(40, "'All' shows the distance among trees from the complete pools (all eight trees were identical)", "'All' shows the distance among trees from the complete pools (⟦FIG5_ALL⟧)")

R(42, "(gCF; Spearman ρ = 0.68, p = 0.0004), the site concordance factor (sCF; ρ = 0.66, p = 0.0006) and the ASTRAL local posterior probability (localPP; ρ = 0.80, p = 5 × 10−6; n = 23 clades;",
  "(gCF; Spearman ρ = 0.69, p = 0.0003), the site concordance factor (sCF; ρ = 0.70, p = 0.0003) and the ASTRAL local posterior probability (localPP; ρ = 0.86, p = 5 × 10−8; n = 22–25 clades;")
R(42, "All six alternative resolutions of the three sensitive nodes had low gene concordance (mean gCF 19–34%).", "All resolutions of the sensitive nodes for which concordance could be computed had low gene concordance (mean gCF 14–38%).")
R(42, "three of the 17 stable clades had mean gCF ≤ 35%, including a clade recovered by every pipeline with a mean gCF of 21%", "two of the 16 stable clades had mean gCF ≤ 35%, including a clade recovered by every pipeline with a mean gCF of 24%")

# ---------------------------------------------------------------- Discussion
R(46, "A single-sample multiverse attributed that variation mainly to orthology and to the species-tree method.", "A single-sample multiverse attributed that variation mainly to orthology.")
R(48, "explaining half of the topological variance", "explaining a third of the topological variance")
R(52, "The choice between concatenation and ASTRAL was the second major source of variation in Experiment 1, mainly through the position of Nadsonia.", "The choice between concatenation and ASTRAL explained less of the topological variance in Experiment 1 (5.5%) but determined the resolution of three of the four sensitive nodes: every alternative resolution of N2, N3 and N4 came from ASTRAL analyses.")
R(59, "the factors with no detectable effect in a pilot, here alignment and trimming, can be fixed in later stages", "the factors with little or no effect in a pilot, here the aligner and, largely, trimming, can be fixed or reduced in later stages")
R(49, "the differences among the three criteria were small compared with the differences among random samples of loci within each criterion.",
  "we detected no effect of the orthology criterion beyond the differences among random samples of loci within each criterion. With ten subsamples per criterion, effects larger than about 10% of topological variance would probably have been detected, but smaller effects cannot be excluded, and the criteria did differ slightly in the properties of their loci, such as divergence and compositional heterogeneity.")
R(49, " Notably, OrthoFinder itself produced different pools when rerun in a new software environment, a reminder that orthology inference is a source of variation even before an orthology criterion is chosen.", "")
R(52, "In Experiment 2, the method effect did not disappear but depended on the subsample: a third of the topological variance was due to the subsample × method interaction.",
  "In Experiment 2, the method retained a small main effect (5–9% of topological variance, depending on the distance), but most method-related variation depended on the subsample: about a third of the topological variance was due to the subsample × method interaction.")
R(52, "and its convergence on the concatenation tree as loci were added", "and its convergence on the concatenation tree with the complete locus pools")
A(52, " ⟦DISC_STD⟧")
R(53, "In contrast, substitution models had little effect.", "In contrast, substitution models had little effect (0.5–1.1% of topological variance when separated from the method; Table S5).")
R(55, "Yet neither the aligner nor the trimming strategy affected the species tree in either experiment.",
  "Yet the aligner had no detectable effect on the species tree, and trimming had only a small effect in Experiment 1 (3.7% of topological variance) and none in Experiment 2 (0.01%).")
R(57, "The DSI addresses this complementary question. Reported together with factor-specific effect sizes and with the variation among locus subsamples, it states",
  "The DSI addresses this complementary question, but it has limitations that should be explicit. The DSI is simply the frequency of a clade over a defined set of pipelines, so it is conditional on the design: on which alternatives are included and on how many pipelines represent each. In our design, concatenation contributed three of the five species-tree levels; weighting concatenation and ASTRAL equally changed DSI values by at most 0.04 (Table 2; Table S9). Its novelty therefore lies not in the statistic, which is a clade frequency like bootstrap or jackknife proportions, but in the set over which it is computed, an explicit multiverse of analytical decisions replicated over locus samples, and in its decomposition into sampling, analytical and interaction components. Reported together with this decomposition, it states")
R(62, "fast tree searches, a restricted set of candidate models and the PMSF approximation of the C20 mixture model.",
  "fast tree searches, a restricted set of candidate models and the PMSF approximation of the C20 mixture model. ⟦LIM_STD⟧")
R(62, "In Experiment 3, subsamples larger than 50 loci could overlap, more so in the smaller strict pool, which reduces variation among subsamples and complicates the comparison of criteria at 400 loci. The OrthoFinder pools of Experiment 1 differed from those of Experiments 2 and 3, although this cannot explain the replicated results because the BUSCO pool, which produced the apparent orthology effect, was identical in all experiments.",
  "⟦LIM_OVERLAP⟧ The power of the nested test is limited by the number of subsamples: with ten per criterion, orthology effects smaller than about 10% of topological variance could go undetected.")

# ---------------------------------------------------------------- Methods
R(69, "BUSCO v5 in protein mode", "BUSCO v6.1.0 in protein mode")
R(69, "In Experiment 1, the strict and relaxed OrthoFinder pools contained 933 and 1,709 loci. Experiments 2 and 3 were run after the software environment had been reinstalled, and rerunning OrthoFinder on the same proteomes yielded larger pools (1,027 and 1,932 loci), whereas the BUSCO pool was identical; OrthoFinder subsamples for Experiments 2 and 3 were drawn from these new pools.",
  "The strict and relaxed OrthoFinder pools contained 1,027 and 1,932 loci.")
_UNUSED = ("To identify the cause of this difference, we reran OrthoFinder 3.2 on the same proteomes (all 121,382 sequence identifiers were unchanged). Pools built from the orthogroups of its initial graph-clustering (MCL) step reproduced exactly the Experiment 1 pools (933 and 1,709 loci), whereas pools built from the final orthogroups, which OrthoFinder 3 refines using gene trees, reproduced the pools of Experiments 2 and 3. Because our locus-selection script uses the MCL orthogroup file when the final orthogroup file is absent, the Experiment 1 pools most likely derived from an OrthoFinder run that had not completed its final stage. The original output was not retained, but each of the 100 OrthoFinder loci sampled for Experiment 1 has exactly the gene membership of a group in the reconstructed MCL-stage pools. These loci also correspond to single orthogroups of the final output: the 50 strict loci are all in the updated strict pool, and the 50 relaxed loci are all in the updated relaxed pool (31 of them also in the updated strict pool) (Table S2). To test whether the pool version affected the conclusions, we repeated Experiment 1 with samples from the updated pools (Section 4.3). ")
INS(69, "Phylogenetic informativeness of the pools. For the 500 loci of each criterion analysed in Experiment 2 (ten subsamples of 50 loci), we computed taxon occupancy, alignment length, proportion of missing data, proportions of variable and parsimony-informative sites and mean uncorrected p-distance from the MAFFT L-INS-i alignments; relative composition variability (RCV) [67]; gene-tree length and treeness (proportion of tree length on internal branches) [67] from the ModelFinder gene trees; a saturation index, the slope of the regression of uncorrected p-distances on patristic distances [68]; and the nRF between each gene tree and the complete-pool concatenated tree of the strict pool, pruned to shared taxa. Distributions were compared among criteria with Kruskal–Wallis tests, and subsample means were related to the frequency of N1a in each subsample with Spearman's rank correlation (Table S8).")
R(71, "From each orthology pool, 50 loci were sampled at random (seed 42).",
  "Each factor corresponds to one stage of the workflow, and its levels are alternative tools or settings for that stage (Table 1). The orthology factor is a locus-selection strategy that combines the homology-inference approach (BUSCO profile hidden Markov models of predefined conserved genes versus OrthoFinder clustering of the analysed proteomes), the copy-number rule and the taxon-occupancy threshold, together with the particular loci sampled from the resulting pool; this last component is the confound addressed in Experiment 2. From each orthology pool, 50 loci were sampled at random (seed 42); these samples were also the first subsamples of Experiment 2 (Section 4.4).")
A(74, " Because the two species-tree methods were combined with different models, this stage is a composite factor. We therefore also analysed method and model separately: in the 2 × 2 subset crossing concatenation and ASTRAL with LG+G4 and ModelFinder (for ASTRAL, the model refers to the gene trees), and among the three concatenation models (Section 4.7).")
A(75, " To assess whether these choices affected the results, we repeated the analyses of a representative subset, the first three Experiment 2 subsamples of each criterion (MAFFT L-INS-i, untrimmed). Gene trees were inferred with the standard IQ-TREE search under ModelFinder, with 1,000 ultrafast bootstrap [69] and 1,000 Shimodaira–Hasegawa-like approximate likelihood ratio test (SH-aLRT) [70] replicates; ASTRAL species trees were inferred from these gene trees without collapsing and after collapsing branches with ultrafast bootstrap support below 10% and below 50% [71]. Supermatrices of the same nine subsamples were reanalysed with the fast search under ten different random seeds, under LG+G4 and under the ModelFinder-selected model, and the supermatrix of the first subsample of each criterion was analysed under LG+G4 with the standard search in two independent runs. Fast and standard trees were compared by nRF and log-likelihood (Table S11).")
R(77, "we drew six disjoint subsamples of 50 loci from each orthology pool", "we drew ten disjoint subsamples of 50 loci from each orthology pool")
R(77, "The first BUSCO subsample was identical to the BUSCO sample of Experiment 1. Since aligner and trimming had no detectable effect in Experiment 1 (see Results)", "The first subsample of each criterion was the Experiment 1 sample. Since the aligner had no detectable effect and trimming only a small one in Experiment 1 (see Results)")
R(77, "giving 3 criteria × 6 subsamples × 2 trimming strategies × 5 methods = 180 species trees.", "giving 3 criteria × 10 subsamples × 2 trimming strategies × 5 methods = 300 species trees.")
R(79, "larger subsamples were drawn independently and could therefore share loci.", "larger subsamples were drawn independently and could therefore share loci. ⟦M_OVERLAP⟧")
R(79, "Finally, we analysed the complete pools (1,027–1,947 loci) with ASTRAL under both gene-tree models for all three criteria and by concatenation under both models for the strict pool, giving eight complete-pool trees.",
  "⟦M_FULL⟧")

# 4.7
R(83, "To partition topological variance, we applied distance-based redundancy analysis", "For trees i and j with sets of non-trivial bipartitions Bi and Bj, nRFij = |Bi Δ Bj| / [2(n − 3)], with n = 23 taxa. To partition topological variance, we applied distance-based redundancy analysis")
R(83, "to the nRF matrix: the matrix was Gower-centred and the share of total variance explained by a factor was computed as the trace of the projected matrix. In Experiment 1, the design is balanced and fully crossed, so marginal and partial contributions coincide; significance was assessed with 999 permutations of factor labels",
  "and PERMANOVA [72] to the distance matrix D. With A = [−½ dij²] and the Gower-centred matrix G = (I − 11′/N) A (I − 11′/N), the total sum of squares is SST = tr(G). For a linear model with hat matrix H = X(X′X)⁻X′, the explained sum of squares is tr(HG); terms were entered sequentially, and the sum of squares of the kth term was SSk = tr[(Hk − Hk−1)G], where Hk is the hat matrix of the model containing the first k terms, with R²k = SSk / SST. All designs are balanced, so sequential and partial sums of squares coincide for main effects. In Experiment 1, the model contained the four main effects and their six two-way interactions, with the higher-order interactions as residual; main effects were tested against the residual with 999 free permutations of trees, and interactions with 999 permutations of residuals under the reduced model [74], following")
INS(83, "Because nRF is not a Euclidean distance, G can have negative eigenvalues, and sums of squares of terms with little effect can then be negative. With nRF, the sum of the negative eigenvalues of G was 32% of the sum of the positive eigenvalues in Experiment 1, 33% in Experiment 2 and up to 22% in Experiment 3 (Table S6). Because each tree can be represented as a binary vector xi indicating which of the bipartitions observed across all trees it contains, |Bi Δ Bj| = ‖xi − xj‖², so the RF distance is a squared Euclidean distance and √nRF is Euclidean. We therefore repeated every analysis with √nRF, with redundancy analysis of the binary bipartition matrix (which is equivalent) and with the Lingoes correction of nRF [73]. The main text reports nRF results, for comparability with the original analyses, and notes where conclusions differed; complete tables with degrees of freedom, sums of squares, mean squares, pseudo-F, R², permutation schemes and p-values for every distance are given in Table S4.")
R(84, "We therefore tested orthology with a nested pseudo-F statistic, the orthology mean square divided by the mean square of subsamples within criteria, and assessed its significance by permuting whole subsamples among criteria (9,999 permutations). The partial contributions of subsample within criterion, species-tree method and trimming were tested with 999 permutations restricted within strata of the remaining factors. The contribution of the subsample × method interaction was computed as the additional variance explained by adding this term to the model with all main effects and the orthology × method interaction.",
  "Subsamples were therefore treated as a random factor nested in orthology criteria. The model contained orthology (2 df), subsample(orthology) (3(r − 1) df, with r subsamples per criterion), trimming (1 df), species-tree method and model (4 df), orthology × method (8 df) and subsample(orthology) × method (12(r − 1) df), with all trimming interactions in the residual. Following the expected mean squares of this mixed model, orthology was tested with a nested pseudo-F statistic, the orthology mean square divided by the mean square of subsamples within criteria, by permuting whole subsamples among criteria (9,999 permutations); orthology × method was tested against subsample(orthology) × method in the same way; the species-tree method was tested against subsample(orthology) × method, by permuting method labels within subsample × trimming strata; subsample(orthology) and trimming were tested against the residual, by permutations restricted within strata of the remaining factors; and subsample(orthology) × method was tested against the residual by permutation of residuals (999 permutations unless stated). To separate method from model, the same structure was fitted to the 2 × 2 subset described in Section 4.3, with method, model and their interaction in place of the five-level factor. Experiment 3 was analysed in the same way for each subsample size.")
INS(84, "Uncertainty in the variance components of Experiment 2 was estimated with a cluster bootstrap [75]: subsamples were resampled with replacement within each criterion, with all trees of a resampled subsample kept together, and the components were recomputed (2,000 replicates; percentile 95% confidence intervals). The power of the nested orthology test was estimated by simulation. For r = 3, 6 or 10 subsamples per criterion, r subsamples of each criterion were drawn at random and randomly assigned to three pseudo-criteria, so that no real orthology effect was present, and an effect of size δ was added by increasing the squared √nRF distance between trees of different pseudo-criteria by δ² (equivalent to adding a Euclidean dimension that separates the pseudo-criteria). For each r and δ (0–0.2), the nested test (199 permutations) was applied to 400 simulated datasets, and power was the proportion with p ≤ 0.05; the mean R² attributed to orthology at each δ expresses the effect on the scale reported in the Results (Table S7).")
R(85, "for each of the six subsample indices of Experiment 2", "for each of the ten subsample indices of Experiment 2")
R(85, "(20 combinations per criterion, 60 in total)", "(120 combinations per criterion, 360 in total)")
R(86, "In Experiment 2, the same quantities were computed together with the standard deviation of clade frequency among subsamples of the same criterion.",
  "In Experiment 2, the same quantities were computed together with the standard deviation of clade frequency among subsamples of the same criterion. Because the DSI depends on the number of pipelines representing each alternative, and concatenation accounted for three of the five species-tree levels, we also computed a method-balanced DSI in which concatenation and ASTRAL pipelines carry equal total weight, and DSIs computed separately for each method. To attribute the instability of each clade to its sources, we decomposed the variance of its presence (1) or absence (0) across trees with the same sequential linear models used for the topological variance, and summed the shares of the terms into a sampling component (orthology and, in Experiment 2, subsample(orthology)), an analytical component (aligner, trimming and species-tree method), an interaction component (orthology × method and subsample(orthology) × method) and a residual (Table S9).")
R(88, "DIAMOND 2.2.8, BUSCO 5.8.3,", "DIAMOND 2.2.8, BUSCO 6.1.0,")

# ---------------------------------------------------------------- Conclusions
R(90, "topological uncertainty was concentrated in three nodes", "topological uncertainty was concentrated in four nodes")
R(90, "Alignment and trimming had no detectable effect at this scale.", "Alignment had no detectable effect and trimming only a small one at this scale.")
R(90, "A single-sample design attributed this uncertainty mainly to the orthology criterion and to the choice between concatenation and coalescent-based inference.", "A single-sample design attributed this uncertainty mainly to the orthology criterion.")
R(90, "showed that the orthology effect was due to locus sampling, and that the method effect depended on the loci analysed; both vanished with the complete locus pools.",
  "showed that the apparent orthology effect could be explained by locus sampling, with no detectable orthology effect beyond it, and that the method effect depended largely on the loci analysed; ⟦CONC_FULL⟧")

# ---------------------------------------------------------------- Supplementary materials
A(91, " Table S4: Complete PERMANOVA tables for all experiments and distance measures; Table S5: Species-tree method versus substitution model; Table S6: Eigenvalue spectra of the Gower-centred matrices; Table S7: Cluster-bootstrap confidence intervals and power simulation; Table S8: Phylogenetic informativeness of the loci of each orthology criterion; Table S9: Decision-sensitivity indices and their decomposition; Table S10: Locus overlap among subsamples and analyses of disjoint subsamples (Experiment 3); Table S11: Fast versus standard tree searches; Table S12: Complete-pool species trees.")

# ---------------------------------------------------------------- Tables
# Table 1 (T[1]) unchanged. Table 2 (T[2])
cell_replace(2, 0, 3, "Exp. 2 (six subsamples per criterion; 180 trees)", "Exp. 2 (ten subsamples per criterion; 300 trees)")
cell_replace(2, 1, 3, "76%; 73–77% within each criterion", "69%; 66–72% within each criterion; sampling 70%, analytical 4%, interaction 26%")
cell_replace(2, 2, 3, "24%; found in subsamples of every criterion", "31%; found in subsamples of every criterion")
cell_replace(2, 1, 2, "69%; orthology (0.92): all OrthoFinder pipelines", "61%; orthology (0.92): 82–93% of OrthoFinder pipelines")
cell_replace(2, 2, 2, "31%; 92% of BUSCO pipelines", "32%; 92% of BUSCO pipelines")
cell_replace(2, 3, 2, "66%; species-tree method (0.72): 94% of concatenation pipelines", "91% (method-balanced 88%); species-tree method (0.28): all concatenation pipelines")
cell_replace(2, 4, 2, "34%; 75–78% of ASTRAL pipelines", "9%; 19–28% of ASTRAL pipelines")
cell_replace(2, 5, 2, "92%; species-tree method (0.22)", "92% (method-balanced 90%); species-tree method (0.31): all concatenation pipelines")
cell_replace(2, 6, 2, "7%; mostly ASTRAL with ModelFinder gene trees", "8%; only ASTRAL, mostly with ModelFinder gene trees")
cell_replace(2, 3, 3, "86%; 94% concatenation, 74% ASTRAL", "79% (method-balanced 76%); 91% concatenation, 60% ASTRAL; sampling 51%, analytical 15%, interaction 32%")
cell_replace(2, 4, 3, "14%", "21%")
cell_replace(2, 5, 3, "97%", "91%; sampling 49%, analytical 6%, interaction 37%")
cell_replace(2, 6, 3, "3%", "8%")
for r, old in [(1, "8/8"), (2, "0/8"), (3, "8/8"), (4, "0/8"), (5, "8/8"), (6, "0/8")]:
    cell_replace(2, r, 4, old, "⟦T2_FULL_YES⟧" if old == "8/8" else "⟦T2_FULL_NO⟧")
R(30, "Complete pools: the eight trees computed from all loci of each orthology pool.",
  "Method-balanced: frequency with concatenation and ASTRAL pipelines weighted equally. Sampling, analytical and interaction: shares of the variance in the presence of the clade attributable to locus sampling (criterion and subsample), analytical decisions and their interaction (Section 4.7; Table S9). Complete pools: the ⟦N_FULL⟧ trees computed from all loci of each orthology pool.")
def t2_add_row(after, texts, template=None):
    from docx.table import _Row
    t = T[2]; src = t.rows[after]._tr
    new = copy.deepcopy(t.rows[after if template is None else template]._tr); src.addnext(new); nr = _Row(new, t)
    for cell, txt in zip(nr.cells, texts):
        pars = cell.paragraphs
        for extra in pars[1:]: extra._p.getparent().remove(extra._p)
        par = pars[0]; rs = [r for r in _runs(par) if _text(r)]
        if not rs:
            if txt: raise ValueError("empty template cell")
            continue
        for r in rs[1:]: r.getparent().remove(r)
        _set_text(rs[0], txt)
        if txt: _highlight(rs[0])
t2_add_row(6, ["N4", "Eremothecium sister to Kluyveromyces", "86% (method-balanced 83%); species-tree method (0.42): all concatenation pipelines",
               "91% (method-balanced 89%); 100% concatenation, 78% ASTRAL; sampling 22%, analytical 15%, interaction 56%", F("⟦T2_FULL_YES⟧")], template=5)
t2_add_row(7, ["", "Eremothecium sister to Lachancea", "13%; 25–42% of ASTRAL pipelines, only with OrthoFinder loci", "9%", F("⟦T2_FULL_NO⟧")])
t2_add_row(2, ["", "CUG-Ser2 sister to both groups", "7%; mainly relaxed OrthoFinder loci, most often with BMGE", "0%", F("⟦T2_FULL_NO⟧")])
# Table 3 (T[3])
cell_replace(3, 1, 2, "(59.5%)", "(58.8%; 95% CI 41–67%)")
cell_replace(3, 2, 2, "0.9% (p = 0.95) once locus sampling was replicated", "1.5% (p = 0.81) once locus sampling was replicated; effects above about 10% would probably have been detected")
cell_replace(3, 3, 2, "No detectable effect (0.2%)", "Little or no effect (0.6–1.2%)")
cell_replace(3, 5, 2, "Little effect among LG, ModelFinder and C20 in concatenated analyses", "Little effect among LG, ModelFinder and C20 in concatenated analyses (≤ 1.1% when separated from the method)")
cell_replace(3, 6, 2, "(33.9% interaction)", "(31.0% interaction; main effect 5.2%)")
cell_replace(3, 2, 2, "Apparent 49.9% effect", "Apparent 32.6% effect")
cell_replace(3, 4, 2, "No detectable effect despite threefold changes in matrix length", "Small effect in a single sample (3.7%) and none once locus sampling was replicated, despite threefold changes in matrix length")
cell_replace(3, 6, 2, "30.4% in a single-sample design", "5.5% in a single-sample design, but it determined three of the four sensitive nodes")
cell_replace(3, 6, 2, "and vanished with all loci", "⟦T3_FULL⟧")

# Abbreviations (T[4]): add rows, keep alphabetical order
def add_abbrev(after_text, abbr, full):
    t = T[4]
    for row in t.rows:
        if row.cells[0].text.strip() == after_text:
            new = copy.deepcopy(row._tr); row._tr.addnext(new)
            from docx.table import _Row
            nr = _Row(new, t)
            for cell, txt in zip(nr.cells, (abbr, full)):
                par = cell.paragraphs[0]
                rs = [r for r in _runs(par) if _text(r)]
                for r in rs[1:]: r.getparent().remove(r)
                _set_text(rs[0], txt); _highlight(rs[0])
            return
    raise ValueError(after_text)
add_abbrev("PMSF", "RCV", "relative composition variability")
add_abbrev("sCF", "SH-aLRT", "Shimodaira–Hasegawa-like approximate likelihood ratio test")
add_abbrev("nRF", "PERMANOVA", "permutational multivariate analysis of variance")

# ---------------------------------------------------------------- new references (plain text, highlighted)
NEWREFS = [
    "67. \tPhillips, M.J.; Penny, D. The Root of the Mammalian Tree Inferred from Whole Mitochondrial Genomes. Mol. Phylogenet. Evol. 2003, 28, 171–185, doi:10.1016/S1055-7903(03)00057-5.",
    "68. \tPhilippe, H.; Sörhannus, U.; Baroin, A.; Perasso, R.; Gasse, F.; Adoutte, A. Comparison of Molecular and Paleontological Data in Diatoms Suggests a Major Gap in the Fossil Record. J. Evol. Biol. 1994, 7, 247–265, doi:10.1046/j.1420-9101.1994.7020247.x.",
    "69. \tHoang, D.T.; Chernomor, O.; von Haeseler, A.; Minh, B.Q.; Vinh, L.S. UFBoot2: Improving the Ultrafast Bootstrap Approximation. Mol. Biol. Evol. 2018, 35, 518–522, doi:10.1093/molbev/msx281.",
    "70. \tGuindon, S.; Dufayard, J.-F.; Lefort, V.; Anisimova, M.; Hordijk, W.; Gascuel, O. New Algorithms and Methods to Estimate Maximum-Likelihood Phylogenies: Assessing the Performance of PhyML 3.0. Syst. Biol. 2010, 59, 307–321, doi:10.1093/sysbio/syq010.",
    "71. \tZhang, C.; Rabiee, M.; Sayyari, E.; Mirarab, S. ASTRAL-III: Polynomial Time Species Tree Reconstruction from Partially Resolved Gene Trees. BMC Bioinformatics 2018, 19, 153, doi:10.1186/s12859-018-2129-y.",
    "72. \tLegendre, P.; Anderson, M.J. Distance-Based Redundancy Analysis: Testing Multispecies Responses in Multifactorial Ecological Experiments. Ecol. Monogr. 1999, 69, 1–24, doi:10.1890/0012-9615(1999)069[0001:DBRATM]2.0.CO;2.",
    "73. \tLegendre, P.; Legendre, L. Numerical Ecology, 3rd ed.; Elsevier: Amsterdam, The Netherlands, 2012; ISBN 978-0-444-53868-0.",
    "74. \tAnderson, M.J.; ter Braak, C.J.F. Permutation Tests for Multi-Factorial Analysis of Variance. J. Stat. Comput. Simul. 2003, 73, 85–113, doi:10.1080/00949650215733.",
    "75. \tField, C.A.; Welsh, A.H. Bootstrapping Clustered Data. J. R. Stat. Soc. Ser. B Stat. Methodol. 2007, 69, 369–390, doi:10.1111/j.1467-9868.2007.00593.x.",
]
for p_ in d.paragraphs:
    if p_.style.name == "Bibliography" and "OrthoFinder: Improved Phylogenetic Orthology Inference" in p_.text:
        replace(p_, "Nat. Methods 2026, 1–7,", "Nat. Methods 2026, 23, 1327–1333,")
last_ref = [p for p in d.paragraphs if p.style.name == "Bibliography"][-1]
anchor = last_ref
for ref in NEWREFS:
    anchor = insert_after(anchor, ref)


# ---------------------------------------------------------------- Figures 2, 3, 4 and 6 (Experiment 1 with the complete OrthoFinder pools; Experiment 2 with ten subsamples)
from PIL import Image
FIGDIR = "/mnt/project-files/multiverso/revision/figures"
def replace_figure(num):
    png = f"{FIGDIR}/Figure{num}_v4_docx.png"
    ps = d.paragraphs
    cap = [i for i, p in enumerate(ps) if p.text.startswith(f"Figure {num}.")][0]
    n = 0
    for j in range(cap - 3, cap):
        for b in ps[j]._p.findall(".//" + qn("a:blip")):
            part = d.part.related_parts[b.get(qn("r:embed"))]
            part._blob = open(png, "rb").read(); n += 1
            W, H = Image.open(png).size
            for e in ps[j]._p.findall(".//" + qn("wp:extent")) + ps[j]._p.findall(".//" + qn("a:ext")):
                cx = int(e.get("cx")); e.set("cy", str(round(cx * H / W)))
    assert n == 1, (num, n)
for num in (2, 3, 4, 6):
    replace_figure(num)

# ---------------------------------------------------------------- italic genus/species names in highlighted (new) text
GENERA = ["Eremothecium", "Kluyveromyces", "Lachancea", "Saccharomyces", "Nakaseomyces", "Nadsonia", "Yarrowia", "Sugiyamaella",
          "Ascoidea", "Saccharomycopsis", "Hanseniaspora", "Wickerhamomyces", "Pachysolen", "Lipomyces", "fulvescens", "lipolytica", "lignohabitans"]
GRX = re.compile(r"\b(" + "|".join(GENERA) + r")\b")
def _set_italic(r, on):
    rpr = r.find(qn("w:rPr"))
    if rpr is None:
        if not on: return
        from docx.oxml import OxmlElement
        rpr = OxmlElement("w:rPr"); r.insert(0, rpr)
    for tag in ("w:i", "w:iCs"):
        for e in rpr.findall(qn(tag)): rpr.remove(e)
    if on:
        from docx.oxml import OxmlElement
        for tag in ("w:i", "w:iCs"):
            e = OxmlElement(tag); rpr.insert(0, e)
def italicise_names(par_el):
    for r in list(par_el.iter(qn("w:r"))):
        rpr = r.find(qn("w:rPr"))
        if rpr is None or rpr.find(qn("w:highlight")) is None: continue
        t = _text(r)
        if not t: continue
        parts = [x for x in GRX.split(t) if x]
        if len(parts) == 1:
            _set_italic(r, bool(GRX.fullmatch(t))); continue
        prev = r
        for k, part in enumerate(parts):
            nr = r if k == 0 else copy.deepcopy(r)
            _set_text(nr, part); _set_italic(nr, bool(GRX.fullmatch(part)))
            if k: prev.addnext(nr)
            prev = nr
for p_ in d.element.body.iter(qn("w:p")):
    italicise_names(p_)

# sanity: no unfilled tokens
txt = "\n".join(p.text for p in d.paragraphs) + "\n".join(c.text for t in d.tables for r in t.rows for c in r.cells)
assert "⟦" not in txt
d.save(OUT)
print("saved", OUT)
