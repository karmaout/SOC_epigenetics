"""Build the exploratory trajectory report from verified animal-level results."""
from pathlib import Path
import html
import json
import re
import pandas as pd
from PIL import Image as PILImage
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak, Image

root = Path('results/trajectory_20261110')
pdf = Path('reports/pdf/SOC_exploratory_trajectory_analysis_20261110.pdf')
read = lambda name: pd.read_csv(root/name, sep='\t')
qc = json.loads((root/'qc/verification.json').read_text())
assert qc['status'] == 'PASS'
condition = read('tables/condition_association_tests.tsv')
primary = condition[condition.model == 'primary']
activity = read('tables/heldout_activity_association_tests.tsv')
hits = activity[activity.q_BH < .05].sort_values(['region', 'lineage', 'gene'])
stability = pd.concat([read(f'qc/{r}_trajectory_stability.tsv') for r in ['BLA', 'PC']])
stable = read('qc/trajectory_stability_summary.tsv')
exact = read('tables/within_phase_exact_tests.tsv')
assert len(primary) == 36 and not (primary.q_BH < .05).any() and len(hits) == 6
assert hits.region.eq('PC').all() and not hits.stable.any()

styles = getSampleStyleSheet()
for name, size, leading, bold in [('TitleLocal', 21, 25, True), ('HeadLocal', 12, 15, True), ('BodyLocal', 9.2, 12.5, False), ('SmallLocal', 8.1, 10.5, False), ('CellLocal', 8, 10, False)]:
    styles.add(ParagraphStyle(name=name, fontName='Helvetica-Bold' if bold else 'Helvetica', fontSize=size, leading=leading,
        textColor=colors.HexColor('#183d50') if bold else colors.HexColor('#18252d'), spaceAfter=7))
story = []; md = []
plain = lambda text: html.unescape(re.sub('<[^>]+>', '', text))
region_name = lambda r: 'pPC' if r == 'PC' else r
def p(text, small=False):
    story.append(Paragraph(text, styles['SmallLocal' if small else 'BodyLocal'])); md.append(plain(text)+'\n')
def title(text):
    story.append(Paragraph(text, styles['TitleLocal'])); md.append('## '+plain(text)+'\n')
def h(text):
    story.append(Paragraph(text, styles['HeadLocal'])); md.append('### '+plain(text)+'\n')
def table(rows, widths):
    t = Table([[Paragraph(str(c), styles['CellLocal']) for c in row] for row in rows], colWidths=widths, repeatRows=1, hAlign='LEFT')
    t.setStyle(TableStyle([('BACKGROUND', (0,0), (-1,0), colors.HexColor('#e7eff3')), ('VALIGN', (0,0), (-1,-1), 'TOP'),
        ('LINEBELOW', (0,0), (-1,0), .7, colors.HexColor('#91aab7')), ('LINEBELOW', (0,1), (-1,-1), .3, colors.HexColor('#d8e0e5')),
        ('LEFTPADDING',(0,0),(-1,-1),6), ('RIGHTPADDING',(0,0),(-1,-1),6), ('TOPPADDING',(0,0),(-1,-1),4), ('BOTTOMPADDING',(0,0),(-1,-1),4)]))
    story.extend([t, Spacer(1,7)])
    md.extend(['| '+' | '.join(plain(str(c)) for c in rows[0])+' |', '| '+' | '.join('---' for _ in rows[0])+' |'])
    md.extend('| '+' | '.join(plain(str(c)) for c in row)+' |' for row in rows[1:]); md.append('')
def figure(name, width=524):
    path = root/'plots'/name
    with PILImage.open(path) as im: height = width*im.height/im.width
    story.append(Image(str(path), width=width, height=height)); story.append(Spacer(1,5))
    md.append(f'![{name}](plots/{name})\n')
def page(): story.append(PageBreak())
def footer(canvas, doc):
    canvas.setStrokeColor(colors.HexColor('#ccd9e0')); canvas.line(44,43,568,43)
    canvas.setFont('Helvetica', 8); canvas.setFillColor(colors.HexColor('#526773'))
    canvas.drawString(44,30,'SOC | Exploratory RNA trajectories | 10 November 2026'); canvas.drawRightString(568,30,str(doc.page))

title('Exploratory trajectory analysis')
p('<b>No significant condition-related trajectory differences were detected.</b> Across BLA and pPC, none of 36 animal-level tests passed even uncorrected P &lt; 0.05. Six activity-gene/panel associations passed FDR correction in pPC, but all occurred on trajectories that failed the specified stability checks. They do not establish a learning-related transition.')
table([['Dataset and replication','BLA','pPC'], ['VGLUT1 cells','4,311','9,241'],
    ['Animals / animals per condition','12 / 3','12 / 3'], ['Cells: UA / PA / UR / PR','539 / 852 / 429 / 2,491','2,092 / 2,488 / 2,308 / 2,353'],
    ['Candidate trajectories / stable across tested fits','3 / 2','3 / 0']], [254,135,135])
rows = [['Primary condition tests','Tests','P &lt; 0.05','FDR &lt; 0.05','Smallest P','Smallest q']]
for r in ['BLA', 'PC']:
    d = primary[primary.region == r]
    rows.append([region_name(r),len(d),int((d.p_permutation < .05).sum()),int((d.q_BH < .05).sum()),f'{d.p_permutation.min():.4f}',f'{d.q_BH.min():.4f}'])
table(rows, [164,54,76,84,73,73])
figure('animal_mean_pseudotime.png')
p('UA/PA: unpaired/paired acquisition; UR/PR: unpaired/paired retrieval. Each point is one animal. Tests assessed phase, pairing and their interaction for mean pseudotime and lineage membership. BH correction used all 36 primary tests jointly. The sample size is three animals per condition, regardless of the number of cells.', True)
p('<b>Manuscript implication:</b> these results do not currently support a claim that learning drives cells along an inferred trajectory. Non-significance also does not establish absence of a biological effect.', True)

page(); title('Inferred geometry and stability')
p('Trajectories were fitted in 20 RNA PCs, without condition or Fos labels. UMAP displays those fitted pseudotimes; it was not used to fit the curves. The software term "lineage" identifies a candidate expression path, not a demonstrated cellular lineage.', True)
figure('BLA_pseudotime_UMAP.png')
figure('PC_pseudotime_UMAP.png')
rows = [['Region / trajectory','10 PCs rho','30 PCs rho','Balanced rho','Pass all three?']]
for _, s in stable.iterrows():
    d = stability[(stability.region == s.region) & (stability.lineage == s.lineage)].set_index('sensitivity')
    values = [f"{d.loc[t,'rho']:.3f}" if d.loc[t,'matched'] else 'No end match' for t in ['PC10','PC30','balanced']]
    rows.append([region_name(s.region)+' / '+s.lineage, *values, 'Yes' if s.stable else 'No'])
table(rows, [148,94,94,94,94])
p('Pass: same root/terminal cluster, at least 100 shared high-weight cells and |Spearman rho| &gt;= 0.7 in every sensitivity fit. Balanced fits used 83 cells/animal in BLA and 150 in pPC. PCA and cluster assignments remained fixed in this sensitivity; a fully resampled embedding was not tested. BLA Lineage1 was only just above the correlation threshold in its balanced fit.', True)

page(); title('Activity-associated expression patterns')
p('Six of 35 eligible gene/panel-by-trajectory tests passed BH FDR &lt; 0.05, all in pPC. These reflect consistent signs of within-animal associations. Repeated hits for Jun across overlapping branches are not independent biological replications.')
figure('heldout_activity_associations.png')
rows = [['Region / trajectory','Gene or panel','Animals*','Median partial rho','BH q']]
for _, d in hits.iterrows():
    rows.append([region_name(d.region)+' / '+d.lineage, '8-gene IEG panel' if d.gene == 'IEG_panel' else d.gene,
        f'{d.n_negative}/{d.n_informative_animals}',f'{d.median_partial_rho:.3f}',f'{d.q_BH:.4f}'])
table(rows, [143,125,66,112,78])
p('*Animals with negative association / informative animals. The root direction was chosen computationally; a negative association does not mean that activity falls during learning. All six rows failed the trajectory-stability requirement. No BLA gene/panel association passed FDR correction.', True)
h('What this signal can support')
p('The pPC RNA data contain modest activity-associated expression gradients under the primary embedding. The strongest panel association had median partial rho = -0.196. However, pPC pseudotime also correlated with mitochondrial percentage (median within-animal rho approximately -0.46 to -0.51 across branches), and the inferred ordering changed with the sensitivity settings. Gene associations were adjusted for RNA depth and mitochondrial percentage, but residual quality, subtype or library effects remain possible.', True)
p('The panel contains Fos, Fosb, Jun, Egr1, Egr2, Arc, Nr4a1 and Npas4. These genes and additional related activity genes were excluded from PCA. Junb and Dusp1 were unavailable as RNA gene-symbol rows in both input objects; this is an annotation/availability limitation, not evidence of absent expression. Of 54 possible tests, 19 lacked eight informative animals and were not tested.', True)

page(); title('Membership and PR-versus-UR contrasts')
figure('animal_membership_fraction.png')
p('Membership is the per-animal average of curve weights normalized across the three branches for each cell. Branches overlap; these values are not counts of mutually exclusive neuronal subtypes. No primary or QC-adjusted membership model was significant.')
rows = [['PR minus UR','Mean pseudotime difference','Exact P','Membership difference','Exact P']]
for r in ['BLA','PC']:
    for lineage in ['Lineage1','Lineage2','Lineage3']:
        d = exact[(exact.region == r) & (exact.lineage == lineage) & (exact.phase == 'R')].set_index('endpoint')
        rows.append([region_name(r)+' / '+lineage, f"{d.loc['mean_pseudotime','estimate']:+.3f}", f"{d.loc['mean_pseudotime','p_exact']:.2f}",
            f"{d.loc['membership_fraction','estimate']:+.3f}", f"{d.loc['membership_fraction','p_exact']:.2f}"])
table(rows, [142,124,57,144,57])
p('These are separate, two-sided exact comparisons of three PR and three UR animals. With only 20 possible group assignments, the smallest attainable P is 0.10. Therefore, these tests cannot reach P &lt; 0.05 at this sample size. PA-versus-UA results and secondary-family BH values are included in the exported table.', True)
h('Interpretation and useful follow-up')
p('This analysis gives no robust positive condition result to add to the manuscript. The pPC activity associations can be described as exploratory, with their instability shown. A scientifically motivated next step would be to annotate neuronal subtypes independently and examine activity states within a well-supported subtype. Confirming an ordered learning response would require suitable temporal or other independent evidence; additional algorithm searches alone would not establish direction.')
p('The tested endpoints are mean position and relative branch membership. They do not exhaust every possible distributional or gene-specific condition effect. The current analysis used all VGLUT1 cells and did not fit separate Fos-positive/Fos-negative trajectories.', True)

page(); title('Methods and reproducibility')
h('Inputs and trajectory model')
p('The two original Seurat RDS files were read without modification. Cell, library, behavior-group and animal identifiers were checked against the existing consensus-analysis metadata. The same 12 animals contribute the two regional datasets. Each region was analysed separately. All original cells were retained; there was no additional cell-quality filtering or batch integration.', True)
p('Existing SCT residual features were used to recompute 30 PCs after excluding the held-out activity panel, additional activity-related genes, and mitochondrial/ribosomal symbols. BLA used 2,925 features and pPC 2,923. A 20-PC, k = 20 neighbor graph and Louvain clustering (resolution 0.3) produced seven clusters per region. Condition and Fos labels did not determine features, clustering or roots. Slingshot used its default root selection, omega = TRUE, approx_points = 150 and maxit = 20. UMAP was visualization only. Seed: 20261110.', True)
h('Animal-level condition tests')
p('Raw pseudotime was scaled to 0-1 within each primary branch. Animal mean pseudotime used cells with curve weight &gt;= 0.5 and was weighted by that curve weight. Every animal needed at least 20 such cells; all six branches qualified. Membership used all cells, with weights normalized across branches. Animals received equal regression weight.', True)
p('Each endpoint was fitted to phase (-0.5 acquisition, +0.5 retrieval), pairing (-0.5 unpaired, +0.5 paired) and their product. Main effects are averages across the other factor; the interaction is (PR-UR)-(PA-UA). Studentized Freedman-Lane tests used 9,999 reduced-model residual permutations plus the observed statistic. These are approximate tests under residual exchangeability, conditional on the learned geometry. BH correction covered 36 primary terms across regions, branches and endpoints. Reported coefficient intervals are ordinary model-based 95% intervals, not simultaneous or permutation intervals.', True)
p('A separate QC-adjusted family added per-animal mean log1p RNA counts and mitochondrial percentage; none of its 36 tests was significant (minimum q = 0.9861). Other checks used 10/30 PCs, equal-animal curve sampling and leave-one-animal-out coefficient signs. Cluster labels and primary roots were fixed for curve sensitivities. The entire trajectory was not relearned for each omitted animal.', True)
h('Held-out activity validation')
p('RNA values were log1p(counts / cell total x 10,000); the panel was the mean over the eight available genes. Within each animal and branch, rank correlations were adjusted for ranked RNA depth and mitochondrial percentage. Eligibility required at least 20 high-weight cells, five expressing cells and nonconstant expression. A two-sided binomial sign test required at least eight informative animals. BH correction covered the 35 eligible gene/panel-by-branch tests as a separate exploratory family. This tests consistency of association signs, not condition specificity.', True)
h('Execution, verification and files')
p('Executed locally with R 4.5.3, Seurat 5.5.0 and Slingshot 2.18.0. Slingshot and its two new dependencies are isolated under this result bundle; global packages were not updated. Full settings, software session records, intermediate models, per-cell pseudotimes, per-animal values and all tests are saved under results/trajectory_20261110/.', True)
p('Independent checks recomputed animal summaries, regression estimates, exact tests, sign tests, BH values and stability flags. SHA256 checks confirmed both source RDS files, three earlier PDF reports and two earlier result manifests were unchanged. Scripts: prepare_trajectory_inputs.R, fit_trajectory.R, test_trajectory_associations.R, verify_trajectory_results.py and build_trajectory_report.py. RUN_ORDER.txt records execution; artifact_manifest.json records output hashes.', True)
h('Method references')
refs = [
    ('Slingshot documentation: trajectory fitting and root selection', 'https://bioconductor.org/packages/release/bioc/vignettes/slingshot/inst/doc/vignette.html'),
    ('Winkler et al. (2014): residual permutation for the general linear model', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC4010955/'),
    ('Squair et al. (2021): biological replication in single-cell differential analysis', 'https://www.nature.com/articles/s41467-021-25960-2')]
for label, url in refs:
    p(f'<link href="{url}" color="#376d89">{label}</link>', True)
    md.append(f'[{label}]({url})\n')

pdf.parent.mkdir(parents=True, exist_ok=True)
SimpleDocTemplate(str(pdf), pagesize=(612,792), leftMargin=44, rightMargin=44, topMargin=42, bottomMargin=54,
    title='SOC exploratory trajectory analysis', author='SOC analysis', subject='Animal-level exploratory RNA trajectory analysis').build(story, onFirstPage=footer, onLaterPages=footer)
(root/'REPORT.md').write_text('# Exploratory RNA trajectory analysis\n\n'+'\n'.join(md))
print(pdf)
