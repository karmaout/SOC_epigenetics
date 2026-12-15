"""Build a separate, data-driven report for the full regional peak universes."""
from pathlib import Path
import csv, html, json, re
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak, Image

root=Path('results/all_peaks_motifs_20261108')
pdf=Path('output/pdf/SOC_all_peaks_motif_enrichment_20261108.pdf')
def read(path):
    with path.open() as handle:return list(csv.DictReader(handle,delimiter='\t'))
summary={x['region']:x for x in read(root/'tables/region_summary.tsv')}
ap=read(root/'tables/AP1_motif_results.tsv')
top=read(root/'tables/top15_vertebrate_motif_models.tsv')
old=read(Path('results/reviewer_revision_20261108/motifs/AP1_summary.tsv'))
manifest=json.loads((root/'input_manifest.json').read_text())
qc=read(root/'tables/sequence_weight_QC.tsv')
valid={r:json.loads((root/'homer'/r/'validation.json').read_text()) for r in ['BLA','PC']}
peak_qc=read(root/'RDS_peak_universe_check.tsv')
assert len(ap)==16 and len(top)==30
assert all(valid[r]['n_targets_retained']==manifest[r]['n_input_peaks'] for r in valid)
assert all(x['all_peak_ids_match']=='TRUE' and x['zero_count_peaks']=='0' for x in peak_qc)
def region(r):return 'pPC' if r=='PC' else r
def qfmt(value):return '&lt;0.00005' if float(value)==0 else f'{float(value):.3g}'
def percent(value):return f'{float(value):.2f}%'
def fold(value):return f'{float(value):.2f}x'
styles=getSampleStyleSheet()
for name,size,leading,bold in [('TitleLocal',21,25,True),('HeadLocal',12,16,True),('BodyLocal',9.4,13,False),('SmallLocal',8,10.5,False),('CellLocal',8.1,10.5,False)]:
    styles.add(ParagraphStyle(name=name,fontName='Helvetica-Bold' if bold else 'Helvetica',fontSize=size,leading=leading,textColor=colors.HexColor('#183d50') if bold else colors.HexColor('#18252d'),spaceAfter=8))
story=[];md=[]
def plain(text):return html.unescape(re.sub('<[^>]+>','',text))
def p(text,small=False):
    story.append(Paragraph(text,styles['SmallLocal' if small else 'BodyLocal']));md.append(plain(text)+'\n')
def title(text):story.append(Paragraph(text,styles['TitleLocal']));md.append('## '+plain(text)+'\n')
def h(text):story.append(Paragraph(text,styles['HeadLocal']));md.append('### '+plain(text)+'\n')
def table(rows,widths):
    obj=Table([[Paragraph(str(c),styles['CellLocal']) for c in row] for row in rows],colWidths=widths,repeatRows=1,hAlign='LEFT')
    obj.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e7eff3')),('VALIGN',(0,0),(-1,-1),'TOP'),('LINEBELOW',(0,0),(-1,0),.7,colors.HexColor('#91aab7')),('LINEBELOW',(0,1),(-1,-1),.3,colors.HexColor('#d8e0e5')),('LEFTPADDING',(0,0),(-1,-1),6),('RIGHTPADDING',(0,0),(-1,-1),6),('TOPPADDING',(0,0),(-1,-1),4),('BOTTOMPADDING',(0,0),(-1,-1),4)]))
    story.extend([obj,Spacer(1,8)])
    md.extend(['| '+' | '.join(plain(str(c)) for c in rows[0])+' |','| '+' | '.join('---' for _ in rows[0])+' |'])
    md.extend('| '+' | '.join(plain(str(c)) for c in row)+' |' for row in rows[1:]);md.append('')
def figure(name,ratio):
    story.append(Image(str(root/'plots'/name),width=524,height=524/ratio))
    md.append(f'![{name}](plots/{name})\n')
def page():story.append(PageBreak())
def footer(canvas,doc):
    canvas.setStrokeColor(colors.HexColor('#ccd9e0'));canvas.line(44,43,568,43)
    canvas.setFont('Helvetica',8);canvas.setFillColor(colors.HexColor('#526773'))
    canvas.drawString(44,30,'SOC | Full-peak motif enrichment | 8 November 2026');canvas.drawRightString(568,30,str(doc.page))

title('Motif enrichment across all peaks')
p('Separate analyses of the complete BLA and pPC VGLUT1 ATAC peak universes. Every regional peak was included as a target, with no DEG, DAR, GO, Fos, or condition filter.')
table([['Verified analysis scope','BLA','pPC'],['Input peaks / targets retained',f"{valid['BLA']['n_targets_retained']:,} / {valid['BLA']['n_targets_retained']:,}",f"{valid['PC']['n_targets_retained']:,} / {valid['PC']['n_targets_retained']:,}"],['Shared genomic controls','97,925','97,925'],['Known motif models tested','1,049','1,049'],['AP-1-family models with HOMER q &lt; 0.05',summary['BLA']['n_AP1_significant_HOMER']+' / 8',summary['PC']['n_AP1_significant_HOMER']+' / 8']],[276,124,124])
for r in ['BLA','PC']:
    a=[x for x in ap if x['region']==r];significant=[x for x in a if float(x['q_HOMER_reported'])<.05]
    text=f"<b>{region(r)}:</b> {len(significant)} of eight named AP-1/FOS/JUN models are enriched at HOMER q &lt; 0.05."
    text+=f" Across all eight models, target/control frequency ratios range from {min(float(x['fold_enrichment']) for x in a):.2f}x to {max(float(x['fold_enrichment']) for x in a):.2f}x."
    p(text)
figure('AP1_all_peaks.png',9/5.4)
p('Counts are audited from retained sequence IDs. This tests regional peak sequences against genomic controls; it does not test a PR/UR or Fos+/Fos- contrast, TF occupancy, or a difference between regions.',True)

page();title('Other enriched motif models')
figure('top_vertebrate_motifs.png',10/6.2)
rows=[['Region','Top motif model','Target','Control*','Fold','HOMER q']]
for r in ['BLA','PC']:
    for x in [x for x in top if x['region']==r][:5]:
        rows.append([region(r),html.escape(x['motif_label']),percent(x['target_percent']),percent(x['background_percent']),fold(x['fold_enrichment']),qfmt(x['q_HOMER_reported'])])
table(rows,[44,172,71,71,64,102])
for r in ['BLA','PC']:
    s=summary[r]
    p(f"<b>{region(r)}:</b> {s['n_significant_HOMER']} of 1,049 models have HOMER q &lt; 0.05; {s['n_vertebrate_significant_HOMER']} of {s['n_vertebrate_models']} models represented in the vertebrate database meet that threshold. Counts refer to motif models, not independent transcription factors.",True)
p('*Control percentages use HOMER sequence weights. The displayed vertebrate subset does not change correction across all 1,049 models. The complete table retains every model, including nonvertebrate entries in the historical all-motifs collection.',True)

page();title('Relation to the DEG-linked analyses')
p('The earlier 81-peak BLA result was the foreground linked to all six animal-level Fos+/Fos- DEGs within PR. It was not the complete BLA peak universe. The current run expands the foreground to every peak retained in the regional ATAC assays.')
rows=[['Foreground / background','Region','Retained targets','AP-1 sig. / 8','Best HOMER q']]
for r in ['BLA','PC']:
    a=[x for x in ap if x['region']==r]
    rows.append(['All peaks / genomic',region(r),f"{valid[r]['n_targets_retained']:,}",summary[r]['n_AP1_significant_HOMER'],qfmt(min(float(x['q_HOMER_reported']) for x in a))])
for gene_set,label in [('all_DEG_pseudobulk','All pseudobulk DEGs'),('historical_GO','Historical GO set')]:
    for bg in ['genomic','accessible']:
        for r in ['BLA','PC']:
            x=next(x for x in old if x['region']==r and x['gene_set']==gene_set and x['background']==bg)
            rows.append([f'{label} / {bg}',region(r),x['n_target_after_GC'],x['n_AP1_q_lt_005'],qfmt(x['best_q_reported'])])
table(rows,[230,45,62,83,104])
p('Target counts are after HOMER GC filtering. The earlier DEG/GO runs used 10,000-sequence control pools before overlap exclusion and GC filtering (for example, 4,167 of 4,199 pPC DEG-linked targets remained with genomic controls). The new all-peak runs use 97,925 common genomic controls and retain every target. Comparisons across rows are descriptive: different foreground sizes and control pools change power and the hypothesis tested.',True)
h('Interpretation for the manuscript')
both=all(int(summary[r]['n_AP1_significant_HOMER'])>0 for r in ['BLA','PC'])
if both:
    p('AP-1-family sequence enrichment is present in both complete regional peak universes relative to genomic controls. Therefore, an AP-1 result in a DEG-linked subset can reflect a broader property of accessible chromatin. The earlier DEG-linked tests against accessible-peak controls provide the more direct test of specificity to DEG-associated peaks; none of the eight AP-1 models passed HOMER q &lt; 0.05 in those all-pseudobulk-DEG comparisons.')
else:
    p('The full-peak results provide a regional baseline for interpreting enrichment in selected DEG-associated peaks. Specificity to a DEG set should be evaluated against accessible-peak controls using the corresponding foreground, rather than inferred from a genomic-control result alone.')
p('Do not describe the two regional enrichments as evidence of differential AP-1 activity or opposite learning-related binding. A formal between-group comparison is required for those claims. The footprinting direction audit remains a separate analysis.')

page();title('Methods, checks and reproducibility')
h('Sequence inputs and enrichment model')
p('Peak identities were checked directly against the RDS ATAC assays (4,311 BLA and 9,241 pPC cells); every peak matched and none had zero total counts. Sequences were extracted from mRatBN7 using the preceding HOMER -size 200 convention: inclusive center +/- 100 bp, yielding 201 bases per peak. This includes every peak center, not every base of each variable-width peak.')
p('A reproducible pool of 100,000 canonical-chromosome genomic windows was sampled with seed 20261108. Windows overlapping either regional target set were excluded, leaving the same 97,925 control windows for both regions. HOMER applied GC-bin weighting and 3-mer normalization separately for each region. All target weights remained one; every target and control sequence was retained.')
p('HOMER 5.1 known-motif enrichment used findMotifs.pl with -fastaBg, -nomotif, -nogo, -b, -mset all, -nofacts and -keepFiles. The historical all-motifs database contains 1,049 matrix entries and 1,047 distinct names. The eight AP-1-family models were AP-1, Jun-AP1, Fos, Fosl2, Fra1, Fra2, JunB and JunD; related CRE/composite models are exported separately.')
h('Multiple testing and control precision')
p('Primary summaries preserve the q values printed by the installed HOMER version for consistency with the preceding analyses. Its Statistics.pm implementation uses a forward cumulative maximum; a separate standard BH correction was recomputed stably from reported log P values and exported as q_BH_approx and log_q_BH_approx. The approximation reflects rounding of the reported log P. Printed HOMER q = 0 is displayed as q &lt; 0.00005.')
for r in ['BLA','PC']:
    x=next(x for x in qc if x['region']==r and x['group']=='0')
    p(f"{region(r)} control weights sum to {float(x['sum_weights']):,.1f}; the Kish effective sequence count is {float(x['Kish_effective_n']):,.0f}. This diagnostic measures unequal weighting, not the denominator used by HOMER.",True)
p('The genomic pool contains only six windows in the highest GC bin (&gt;=80% GC), which receive large weights. High-GC motif estimates can be sensitive to this limited support. Enrichment is sequence-level and uses pooled peak universes; it does not provide animal-level replication or establish TF occupancy.',True)
h('Execution and saved outputs')
p('HPC array 286616 was submitted with one region per task. The scheduler reported no suitable hosts while compute nodes were administratively closed or unavailable. The completed analyses therefore ran locally with four threads per region using the same input FASTAs and motif database; SHA256 hashes were verified against the HPC copies. Individual execution manifests and validation records accompany both runs.')
p('Results are under results/all_peaks_motifs_20261108/: tables/all_known_motif_results.tsv contains all 2,098 regional tests; AP1_motif_results.tsv contains the 16 primary AP-1-family rows; region_summary.tsv and sequence_weight_QC.tsv provide counts and checks. Raw HOMER tables and HTML are in homer/BLA/ and homer/PC/. Original DEG-linked analyses and source RDS files were preserved.',True)
p('Method reference: <link href="https://homer.ucsd.edu/homer/microarray/fasta.html" color="#376d89">HOMER FASTA motif-enrichment documentation</link>. Exact executable options, database identity, target retention and output checks are recorded from this run.',True)

pdf.parent.mkdir(parents=True,exist_ok=True)
SimpleDocTemplate(str(pdf),pagesize=(612,792),leftMargin=44,rightMargin=44,topMargin=42,bottomMargin=54,title='SOC: all-peak motif enrichment',author='SOC analysis',subject='Complete BLA and pPC VGLUT1 ATAC peak universes').build(story,onFirstPage=footer,onLaterPages=footer)
(root/'REPORT.md').write_text('# Full-peak motif enrichment\n\n'+'\n'.join(md))
print(pdf)
