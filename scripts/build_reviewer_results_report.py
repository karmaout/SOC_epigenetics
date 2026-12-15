"""Build the reviewer analysis report from verified result tables and rendered figures."""
from pathlib import Path
import csv, html, json, re
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak, Image
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib import colors

root=Path('results/reviewer_revision_20261108')
pdf=Path('output/pdf/SOC_reviewer_analysis_results_20261108.pdf')
def read(path):
    with (root/path).open() as h:return list(csv.DictReader(h,delimiter='\t'))
analysis=read('analysis_summary.tsv');motifs=read('motifs/AP1_summary.tsv')
manifests=json.loads((root/'motifs/local_run_manifest.json').read_text())
assert len(manifests)==20 and all(x['n_known_motifs']==1049 for x in manifests)
assert json.loads((root/'qc/reproduction_checks.json').read_text())['RDS_md5_unchanged']
def result(region,contrast,assay):
    return next(x for x in analysis if x['region']==region and x['contrast']==contrast and x['assay']==assay and x['analysis']=='all_cells')
def motif(region,gene_set,background):
    return next(x for x in motifs if x['region']==region and x['gene_set']==gene_set and x['background']==background)
def qfmt(value):return '&lt;0.00005' if float(value)==0 else f'{float(value):.3g}'
def ap1_text(region,method,label):
    g=motif(region,method,'genomic');a=motif(region,method,'accessible')
    gsig=int(g['n_AP1_q_lt_005'])>0;asig=int(a['n_AP1_q_lt_005'])>0
    finding=('AP-1 enrichment persists with both backgrounds.' if gsig and asig else
             'AP-1 enrichment persists versus genomic controls, but not versus accessible-peak controls.' if gsig else
             'AP-1 enrichment is detected only versus accessible-peak controls.' if asig else
             'AP-1 enrichment is not significant with either background.')
    return f'<b>{"pPC" if region=="PC" else region}, {label}:</b> {finding} Best HOMER-reported q: genomic {qfmt(g["best_q_reported"])}, accessible {qfmt(a["best_q_reported"])}.'

styles=getSampleStyleSheet()
styles.add(ParagraphStyle(name='ReportTitle',fontName='Helvetica-Bold',fontSize=21,leading=25,textColor=colors.HexColor('#15384b'),spaceAfter=12))
styles.add(ParagraphStyle(name='ReportH',fontName='Helvetica-Bold',fontSize=12,leading=16,textColor=colors.HexColor('#15384b'),spaceBefore=9,spaceAfter=6))
styles.add(ParagraphStyle(name='ReportBody',fontSize=9.5,leading=13.2,spaceAfter=8))
styles.add(ParagraphStyle(name='ReportSmall',fontSize=8.3,leading=11.4,spaceAfter=6))
styles.add(ParagraphStyle(name='ReportCell',fontSize=8.4,leading=11))
story=[];md=[]
def plain(text):return html.unescape(re.sub('<[^>]+>','',text))
def p(text,small=False):
    story.append(Paragraph(text,styles['ReportSmall' if small else 'ReportBody']));md.append(plain(text)+'\n')
def title(text):
    story.append(Paragraph(text,styles['ReportTitle']));md.append('## '+plain(text)+'\n')
def h(text):
    story.append(Paragraph(text,styles['ReportH']));md.append('### '+plain(text)+'\n')
def table(rows,widths):
    t=Table([[Paragraph(str(c),styles['ReportCell']) for c in r] for r in rows],colWidths=widths,repeatRows=1,hAlign='LEFT')
    t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e7eff3')),('VALIGN',(0,0),(-1,-1),'TOP'),('LINEBELOW',(0,0),(-1,0),.7,colors.HexColor('#91aab7')),('LINEBELOW',(0,1),(-1,-1),.3,colors.HexColor('#d8e0e5')),('LEFTPADDING',(0,0),(-1,-1),7),('RIGHTPADDING',(0,0),(-1,-1),7),('TOPPADDING',(0,0),(-1,-1),6),('BOTTOMPADDING',(0,0),(-1,-1),6)]))
    story.extend([t,Spacer(1,8)])
    md.append('| '+' | '.join(plain(str(c)) for c in rows[0])+' |')
    md.append('| '+' | '.join('---' for _ in rows[0])+' |')
    md.extend('| '+' | '.join(plain(str(c)) for c in r)+' |' for r in rows[1:]);md.append('')
def figure(name,ratio):
    path=root/'plots'/name;assert path.is_file()
    story.extend([Image(str(path),width=524,height=524/ratio),Spacer(1,7)])
    md.append(f'![{name}](plots/{name})\n')
def page():story.append(PageBreak())
def footer(canvas,doc):
    canvas.setStrokeColor(colors.HexColor('#ccd9e0'));canvas.line(44,43,568,43)
    canvas.setFont('Helvetica',8);canvas.setFillColor(colors.HexColor('#526773'))
    canvas.drawString(44,30,'SOC reviewer analyses | 8 November 2026');canvas.drawRightString(568,30,str(doc.page))

title('SOC reviewer analyses<br/>Results and interpretation')
p('Completed RNA/ATAC comparisons, expanded motif enrichment, and PR/UR footprinting provenance audit. New analyses are saved separately from the original RDS files and historical results.')
h('Primary differential results')
rows=[['Region / comparison','RNA up','RNA down','ATAC up','ATAC down']]
for region in ['BLA','PC']:
    for contrast,label in [('FosPositive_PR_vs_UR','Fos+; PR vs UR'),('FosNegative_PR_vs_UR','Fos-; PR vs UR'),('PR_FosPositive_vs_FosNegative','Fos+ vs Fos-; PR')]:
        r=result(region,contrast,'RNA');a=result(region,contrast,'ATAC')
        rows.append([f'{"pPC" if region=="PC" else region}: {label}',r['n_up'],r['n_down'],a['n_up'],a['n_down']])
table(rows,[256,67,67,67,67])
p('Animal-level pseudobulk edgeR models; BH FDR &lt; 0.05 and absolute log2 fold change &gt;= 0.5. Positive effects mean PR &gt; UR, or Fos+ &gt; Fos- within PR. Each primary contrast has three animals per condition or three paired animals.',True)
h('What the three analyses establish')
p('<b>Coordination:</b> No consistent pattern of increased accessibility at upregulated genes and decreased accessibility at downregulated genes was demonstrated. Primary PR/UR analyses detected no DARs in either Fos population; this is not evidence of unchanged chromatin.')
for region in ['BLA','PC']:p(ap1_text(region,'all_DEG_pseudobulk','all pseudobulk DEGs'))
p('<b>Footprinting:</b> No computational PR/UR swap was found. Barcode assignments, BAM read groups, successful TOBIAS commands, contrast order, and plotting signs agree. Selected AP-1-family motifs retain PR-higher scores in BLA and UR-higher scores in pPC.')
p('<b>Main limitation:</b> Sparse Fos+ sampling, especially one BLA PR animal with one cell. Motif controls were sampled reproducibly (10,000 sequences before overlap exclusion); footprinting uses pooled condition signals.',True)

page();title('Design and sample support')
p('Analyses use raw RNA and ATAC count matrices from BLA_VGLUT1.rds and PC_VGLUT1.rds. The saved IEG1 &gt; 0 classification defines Fos+; IEG1 &lt;= 0 defines Fos-. These are operational labels inherited from the analysis, not new measurements of FOS protein. Fos expression itself is not independent validation of this grouping.')
table([['Region','PR library IDs','PR Fos+ cells','UR library IDs','UR Fos+ cells'],['BLA','02BLA, 82BLA, 91BLA','1, 30, 24','90BLA, 93BLA, 95BLA','3, 7, 7'],['pPC','PR1, PR2, PR3','24, 12, 30','UR1, UR2, UR3','21, 3, 54']],[45,147,83,161,88])
h('Models and gene classes')
p('Counts were summed within each library and Fos class. PR/UR comparisons used an unpaired group model; Fos+/Fos- within PR used a library-blocked paired model. Robust edgeR quasi-likelihood testing and TMM normalization were applied separately to each region, assay, and contrast.')
p('RNA filtering used filterByExpr(min.count=10, min.total.count=15); ATAC used min.count=3, min.total.count=10. BH correction covers every tested feature within each model. Up/down classes require FDR &lt; 0.05 and |log2FC| &gt;= 0.5. Non-DEGs are tested genes with FDR &gt;= 0.05. Significant genes below the effect cutoff form a separate class and are excluded from the non-DEG comparator.')
h('Accessibility summaries')
p('Original ChIPseeker peak-to-gene annotations were matched exactly to the RDS peak universes. Promoter annotations within +/- 2 kb of a TSS and all assigned peaks were summarized separately. Normalized CPM was averaged over peaks within each gene, then equally over genes within a class; points represent animals. Only genes with an available mapped peak enter these plots. Proximity annotation does not establish a regulatory link.')
h('Sensitivity and verification')
p('Excluding pseudobulks with fewer than five cells leaves two BLA PR and two BLA UR Fos+ animals. The within-PR BLA comparison then has two complete pairs: its RNA DEG count changes from 6 to 39, demonstrating instability. A single BLA PR/UR Fos+ DAR appears only in this sensitivity run (chr12:46574843-46575671, near Zfp605). It is not a primary finding.')
p('TMMwsp refits preserve the primary DAR counts. TMM, TMMwsp, and depth-only CPM give different overall accessibility scales, so the plots cannot establish global opening or closing. The within-animal DEG-class/non-DEG ratio cancels a common library-size multiplier. Sample MDS and all normalization factors are exported.')
p('Original Fos+ PR/UR DAR tables were reproduced within numerical tolerance (&lt; 10^-6 for logFC, P and FDR); the original RDS MD5 checksums remain unchanged.',True)

page();title('Fos+ versus Fos- within PR')
figure('PR_FosPositive_vs_FosNegative_accessibility.png',10.5/7)
p('This is the comparison underlying the reviewer\'s original coordination request. Gene sets are defined by the matching animal-level RNA comparison, separately for BLA and pPC. Empty categories indicate that no DEGs met the specified thresholds.')
table([['Relative promoter accessibility change*','Upregulated','Downregulated'],['BLA Fos+ minus Fos-','-0.044','Not estimable: no down-DEGs'],['pPC Fos+ minus Fos-','+0.081','+0.017']],[268,91,165])
p('*Difference between group means of log2(DEG-class mean accessibility / non-DEG mean accessibility) calculated within each animal. Values are descriptive; there is no gene-level or cell-level significance claim. The pPC upregulated class has a small relative increase, while the downregulated class does not show a corresponding decrease.',True)
p('BLA changes depend on the peak definition: its upregulated class changes by +0.293 for all assigned peaks but -0.044 for promoters. This inconsistency and the one-cell sample limit a coordinated-regulation interpretation.',True)

page();title('PR versus UR within each Fos class')
figure('FosNegative_PR_vs_UR_accessibility.png',10.5/7)
p('<b>Fos-:</b> BLA has 30 upregulated and 660 downregulated genes; pPC has no significant DEGs. BLA promoter accessibility relative to non-DEGs changes by +0.048 for the upregulated class and -0.0015 for the downregulated class. These small descriptive shifts do not demonstrate coordinated opening and closing.')
p('<b>Fos+:</b> Neither region has significant PR/UR DEGs under the primary model, so up/down gene-set averages and enrichment comparisons cannot be estimated. The exported Fos+ plots show non-DEGs and retain empty DEG categories.')
p('<b>DAR versus DEG-class comparison:</b> All four primary PR/UR analyses have zero DARs. For the within-PR analysis, the one pPC decreased DAR (chr9:10664563-10665456; log2FC -1.755, FDR 0.00125) carries the legacy annotation Girdinl1 / ENSRNOG00000048686, which does not match a tested RNA feature. It is reported separately rather than silently assigned to a DEG class.',True)
p('Consequently, every DEG/non-DEG category has zero mapped DAR-positive genes. Odds ratios and enrichment P values are left non-estimable in the final Fisher-test table. This analysis supplies no evidence for DAR enrichment in upregulated genes and cannot establish biological equivalence.',True)

page();title('Motif design and gene-set provenance')
p('Known-motif enrichment was rerun on accessible peaks assigned to all Fos+/Fos- DEGs within PR, separately in BLA and pPC. The matched GO subset is the intersection of those current DEGs with the historical 37-gene GO list. Both increased and decreased DEGs are included in the all-DEG set.')
rows=[['Region','Gene-set definition','Genes','Input peaks']]
labels={'all_DEG_pseudobulk':'Pseudobulk: all DEGs','GO_subset_pseudobulk':'Pseudobulk: matched GO subset','all_DEG_celllevel':'SCT cell-level: all DEGs','GO_subset_celllevel':'SCT cell-level: matched GO subset'}
for region in ['BLA','PC']:
    sets={x['set']:x for x in read(f'motifs/{region}_set_counts.tsv')}
    for name in labels:rows.append(['pPC' if region=='PC' else region,labels[name],sets[name]['n_genes'],sets[name]['n_peaks']])
    rows.append(['pPC' if region=='PC' else region,'Historical GO input (unchanged)',37,325 if region=='BLA' else 375])
table(rows,[45,331,65,83])
p('The historical BLA and pPC GO inputs both use the same combined 37 genes. They are not strictly region-specific GO-selected DEG lists. The saved correlation script contains PR lists of 55 BLA and 86 pPC genes, whereas the manuscript reports 55 and 110. These discrepancies were preserved and documented rather than silently resolved.',True)
p('The SCT sensitivity analysis was reconstructed with Seurat Wilcoxon testing, min.pct=0.01, adjusted P &lt; 0.05 and |log2FC| &gt;= 0.5. It yields 34 BLA DEGs (all up) and 107 pPC DEGs (98 up, 9 down); it is exploratory because cells are not independent animal replicates. It is not an exact reproduction of the manuscript DEG lists.',True)
p('HOMER v5.1, the recovered motif database (1,049 entries / 1,047 distinct names), binomial scoring, GC and 3-mer normalization, and HOMER-reported adjusted q values were used. Reference windows follow HOMER -size 200 coordinates exactly (201 bases with its inclusive interval convention), verified against HOMER conversion scripts and samtools extraction.',True)
p('Each gene set was tested against fixed genomic and region-specific accessible-peak control pools, sampled with seed 20261108 (10,000 sequences before excluding overlapping target windows). All 20 comparisons completed. These controls differ from the historical default genomic run; the historical GO input was therefore rerun under the same new controls as the all-DEG sets.',True)
p('HOMER removes unmatched GC bins during normalization. Exact retained counts are in qc/motif_background_counts.tsv; the pPC pseudobulk genomic run retains 4,167 of 4,199 target windows. HOMER table headers infer totals from rounded percentages and can differ slightly from actual counts.',True)

page();title('AP-1 enrichment after expanding the set')
figure('AP1_motif_comparison.png',11/5.5)
p('The plot summarizes eight motif labels: AP-1, Jun-AP1, Fos, Fosl2, Fra1, Fra2, JunB and JunD. Related c-Jun-CRE and composite NFAT:AP1/CEBP:AP1 results are exported separately. HOMER-reported q values preserve comparability with the historical output. Its forward cumulative-maximum adjustment is more conservative than standard BH; independently recalculated BH values are also exported. Printed zero q values are shown as &lt;0.00005.',True)
p('The BLA animal-level result is supported by one of eight motifs (Jun-AP1); pPC has eight of eight. Standard BH gives the same AP-1 significance calls across these comparisons. The BLA result should remain qualified given its six-gene input and sparse Fos+ sampling.',True)
for region in ['BLA','PC']:
    p(ap1_text(region,'all_DEG_pseudobulk','animal-level all-DEG set'))
    p(ap1_text(region,'all_DEG_celllevel','reconstructed SCT all-DEG set'))
p('Genomic controls ask whether these sequences carry more AP-1 motifs than genomic controls. Accessible-peak controls ask whether the enrichment exceeds that typical of accessible chromatin in the region. A genomic-background result alone should not be described as DEG-specific enrichment.',True)
p('A weaker q value after changing the gene set does not, by itself, prove that the two sets differ; set size, composition, annotation, and power also change. Enrichment does not demonstrate TF occupancy or identify a unique AP-1 family member. Near-threshold results should be checked with a larger background when compute capacity is available.',True)

page();title('Footprinting: PR/UR order verified')
figure('AP1_footprinting_direction_audit.png',10/4.8)
table([['Evidence checked','Outcome'],['12 region/condition/library barcode files','Exact set matches to the saved cell metadata'],['4 pooled BAM read-group sets','PR: animals 02, 82, 91; UR: 90, 93, 95 in both regions'],['4 ATACorrect + 4 FootprintScores commands','Input and output condition labels agree'],['2 BINDetect commands and comparison table','UR signal first, PR signal second in both regions'],['1,682 original motif change scores','All match the recovered BH-corrected tables']],[231,293])
p('TOBIAS defines a negative condition1_condition2_change score as higher inferred binding in condition2. Thus the original U_R_P_R_change &lt; 0 favors PR. The plotting transformation is -U_R_P_R_change in both regions, so positive plotted values favor PR. No BLA/pPC-specific sign reversal was found. <link href="https://github.com/loosolab/TOBIAS/wiki/BINDetect" color="#216483">TOBIAS BINDetect documentation</link>.',True)
p('The corrected selected AP-1-containing cluster has 17 BLA entries, all PR-higher, and four pPC entries, all UR-higher. This cluster also contains BNC2 or CREB3L4 and is not exclusively AP-1. Different motif IDs for the same named factor can yield different pPC directions; the figure therefore compares identical IDs across regions. Avoid a blanket claim that every AP-1 motif changes in the opposite direction.',True)
p('This is a provenance and direction audit, not a rerun of footprint calling or proof of wet-lab sample identity. The BAMs pool all VGLUT1 cells by condition rather than separating Fos classes, and BINDetect significance is not an animal-level test. Prefer the recovered BH-corrected tables over the older raw-P plotting script.',True)

page();title('How to use the results in the revision')
h('Coordination response')
p('"We compared RNA expression and chromatin accessibility using matched contrasts within each region, with animals as the replication unit. We also summarized accessibility at peaks assigned to upregulated, downregulated, and nonsignificant genes. These analyses did not demonstrate a consistent directional correspondence between expression and accessibility. Sparse Fos-positive sampling and limited replication constrain this interpretation."')
h('Motif response')
p('Report the exact all-DEG and GO-subset definitions, target counts, and background-specific results on page 6. Use "extends beyond the GO-selected subset under the genomic-background analysis" only where that result is significant. If the accessible-background test is not significant, state this explicitly. Do not claim a direct GO-versus-all-DEG difference from their separate q values.')
h('Footprinting response')
p('"We audited barcode assignments, pooled BAM metadata, ATACorrect and FootprintScores commands, and the BINDetect condition order. UR precedes PR in both regional comparisons, and the same sign conversion is applied to both plots. We found no computational condition reversal. Opposite directions among the selected AP-1-family motifs remain in the recovered pooled analysis, with the limitations of inferred occupancy and pooled-condition testing."')
h('Files and reproducibility')
table([['Location under results/reviewer_revision_20261108/','Contents'],['analysis_summary.tsv; tables/','DEG/DAR results, category averages, joins and descriptive comparisons'],['plots/','PDF and PNG accessibility, motif and footprinting figures'],['motifs/AP1_summary.tsv; motifs/homer_10k/','All background/gene-set comparisons and complete HOMER outputs'],['footprinting/; qc/','Barcode and label audit, original scores, sample support and checks'],['inputs/; logs/; sessionInfo.txt','Input hashes, model objects, recovered HOMER source, execution logs and versions']],[300,224])
p('Scripts are in scripts/: run_reviewer_rna_atac.R, summarize_reviewer_coordination.R, check_reviewer_atac_normalization.R, plot_reviewer_accessibility.R, run_reviewer_homer_local.py, summarize_reviewer_motifs.R, collect_reviewer_remote_evidence.py, audit_reviewer_footprinting.py, and extract_reviewer_motif_sequences.py. The local HOMER runner expects the recovered installation at /private/tmp/soc_homer_20261108; its archived source and build manifest are retained.',True)
p('Methods references: <link href="https://bioconductor.org/packages/release/bioc/manuals/edgeR/man/edgeR.pdf" color="#216483">edgeR reference manual</link> (models and TMMwsp); <link href="https://github.com/loosolab/TOBIAS/wiki/BINDetect" color="#216483">TOBIAS BINDetect</link> (score direction and interpretation). Installed analysis versions are recorded separately; the online manual may describe a newer release.',True)
p('<b>Boundaries:</b> No manuscript edits, new wet-lab validation, genome-wide footprint rerun, or direct region-by-condition interaction test was performed. Non-DEGs are not expression-matched controls; peak assignments are proximity based. The historical DEG-list discrepancy and sparse Fos+ support remain unresolved. All motif findings are conditional on the stated gene sets and sampled controls.',True)

pdf.parent.mkdir(parents=True,exist_ok=True)
doc=SimpleDocTemplate(str(pdf),pagesize=(612,792),leftMargin=44,rightMargin=44,topMargin=44,bottomMargin=56,title='SOC reviewer analysis results - 8 November 2026',author='')
doc.build(story,onFirstPage=footer,onLaterPages=footer)
(root/'REPORT.md').write_text('# SOC reviewer analysis results\n\n'+'\n'.join(md)+'\nReferences: [edgeR manual](https://bioconductor.org/packages/release/bioc/manuals/edgeR/man/edgeR.pdf), [TOBIAS BINDetect](https://github.com/loosolab/TOBIAS/wiki/BINDetect).\n')
print(pdf)
