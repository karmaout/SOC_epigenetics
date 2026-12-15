"""Collect reviewer figures and draw two summaries from existing result tables."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess
import tempfile
import pandas as pd
from pypdf import PdfReader, PdfWriter
from PIL import Image
from reportlab.pdfgen import canvas
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph, Table, TableStyle

source = Path('results/reviewer_revision_20261108')
out = Path('reports/figures/reviewer_core_20261116')
out.mkdir(parents=True, exist_ok=True)
groups = ['01_Fos_positive_vs_negative_accessibility', '02_PR_vs_UR_within_Fos', '03_all_DEGs_vs_GO_motifs', '04_normalization_checks', 'source_tables']
for group in groups:
    (out/group).mkdir(exist_ok=True)

copied = []
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def copy_checked(src, dest):
    before = digest(src)
    if dest.exists():
        assert digest(dest) == before, f'Existing destination differs: {dest}'
    else:
        shutil.copy2(src, dest)
    assert digest(src) == digest(dest) == before
    copied.append({'source': str(src), 'destination': str(dest.relative_to(out)), 'sha256': before})

figures = [
    ('F01', groups[0], 'PR_FosPositive_vs_FosNegative_accessibility', 'Average accessibility by DEG class: Fos+ versus Fos- within PR'),
    ('F02', groups[0], 'PR_direct_DEG_vs_nonDEG_accessibility', 'Upregulated, downregulated and non-DEG accessibility by Fos status in BLA and pPC'),
    ('F04', groups[1], 'FosPositive_PR_vs_UR_accessibility', 'Average accessibility by DEG class: PR versus UR in Fos+ cells'),
    ('F05', groups[1], 'FosNegative_PR_vs_UR_accessibility', 'Average accessibility by DEG class: PR versus UR in Fos- cells'),
    ('F06', groups[1], 'FosNegative_PR_vs_UR_relative_accessibility', 'DEG-class accessibility relative to non-DEGs: PR versus UR in Fos- cells'),
    ('F08', groups[2], 'AP1_motif_comparison', 'AP-1 enrichment: all-DEG and GO sets, genomic and accessible-peak controls'),
    ('S01', groups[3], 'PR_FosPositive_vs_FosNegative_normalization_comparison', 'Normalization sensitivity: Fos+ versus Fos- within PR'),
    ('S02', groups[3], 'FosPositive_PR_vs_UR_normalization_comparison', 'Normalization sensitivity: PR versus UR in Fos+ cells'),
    ('S03', groups[3], 'FosNegative_PR_vs_UR_normalization_comparison', 'Normalization sensitivity: PR versus UR in Fos- cells'),
]
for number, folder, stem, _ in figures:
    if number in {'F01', 'F02'}:
        continue
    for ext in ['pdf', 'png']:
        copy_checked(source/'plots'/f'{stem}.{ext}', out/folder/f'{number}_{stem}.{ext}')

tables = ['analysis_summary.tsv', 'tables/DAR_rates_by_DEG_class.tsv', 'tables/DAR_gene_set_Fisher_tests.tsv',
          'tables/accessibility_by_gene_set_and_animal.tsv', 'tables/accessibility_relative_to_nonDEG.tsv',
          'tables/accessibility_relative_change_summary.tsv', 'tables/accessibility_normalization_sensitivity.tsv',
          'motifs/AP1_summary.tsv', 'motifs/AP1_motif_results.tsv', 'motifs/BLA_set_counts.tsv', 'motifs/PC_set_counts.tsv',
          'qc/BLA_sample_support.tsv', 'qc/PC_sample_support.tsv']
for name in tables:
    copy_checked(source/name, out/'source_tables'/Path(name).name)

# The old F02 ratio remains available at its published path.
with tempfile.TemporaryDirectory(prefix='soc_core_accessibility_') as staging:
    stage = Path(staging)
    (stage/'tables').mkdir()
    shutil.copy2(out/'source_tables/accessibility_by_gene_set_and_animal.tsv', stage/'tables/accessibility_by_gene_set_and_animal.tsv')
    subprocess.run(['Rscript', 'scripts/plot_reviewer_accessibility.R', str(stage)], check=True, capture_output=True)
    for number, folder, stem, _ in figures:
        if number == 'F01':
            for ext in ['pdf', 'png']:
                shutil.copy2(stage/'plots'/f'{stem}.{ext}', out/folder/f'{number}_{stem}.{ext}')
    ratio_stem = 'PR_FosPositive_vs_FosNegative_relative_accessibility'
    for ext in ['pdf', 'png']:
        archived = out/groups[0]/f'F02_{ratio_stem}.{ext}'
        if not archived.exists():
            shutil.copy2(stage/'plots'/f'{ratio_stem}.{ext}', archived)
subprocess.run(['Rscript', 'scripts/plot_fos_deg_class_means.R', str(out)], check=True)

summary = pd.read_csv(out/'source_tables/analysis_summary.tsv', sep='\t')
rates = pd.read_csv(out/'source_tables/DAR_rates_by_DEG_class.tsv', sep='\t')
contrasts = ['FosPositive_PR_vs_UR', 'FosNegative_PR_vs_UR']
primary = summary[(summary.analysis == 'all_cells') & summary.contrast.isin(contrasts)]
assert len(primary) == 8 and not primary.duplicated(['region', 'contrast', 'assay']).any()
assert primary.n_target.eq(3).all() and primary.n_reference.eq(3).all()
assert primary[primary.assay == 'ATAC'][['n_up', 'n_down']].to_numpy().sum() == 0
assert primary[['n_up', 'n_down']].to_numpy().sum() == 690
order = [(r, c) for r in ['BLA', 'PC'] for c in contrasts]
labels = [f"{'pPC' if r == 'PC' else r} | {'Fos+' if 'Positive' in c else 'Fos-'}" for r, c in order]
def summary_figure(filename, title, subtitle, columns, values, note, missing=None):
    path = out/groups[1]/f'{filename}.pdf'
    c = canvas.Canvas(str(path), pagesize=(756,331.2))
    c.setTitle(title); c.setFillColor(colors.HexColor('#183d50')); c.setFont('Helvetica-Bold',17)
    c.drawString(30,300,title)
    c.setFillColor(colors.black); c.setFont('Helvetica',9.5); c.drawString(30,278,subtitle)
    cells = [[label, *row] for label, row in zip(labels, values)]
    style = ParagraphStyle('cell',fontName='Helvetica',fontSize=11,leading=14,alignment=1)
    header = ParagraphStyle('header',parent=style,fontName='Helvetica-Bold',fontSize=10,textColor=colors.HexColor('#183d50'))
    rows = [[Paragraph(text,header) for text in ['Population',*columns]]]
    rows += [[Paragraph(text.replace('\n','<br/>'),style) for text in row] for row in cells]
    t = Table(rows,colWidths=[174]+[522/len(columns)]*len(columns),rowHeights=[30]+[38]*4)
    commands = [('VALIGN',(0,0),(-1,-1),'MIDDLE'),('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e7eff3')),
                ('GRID',(0,0),(-1,-1),.5,colors.HexColor('#d1dce3'))]
    for i in range(1,5):
        commands.append(('BACKGROUND',(0,i),(-1,i),colors.HexColor('#f8fafb') if i%2 else colors.white))
    for row,col in missing or set():
        commands.append(('BACKGROUND',(col+1,row+1),(col+1,row+1),colors.HexColor('#eeeeee')))
    t.setStyle(TableStyle(commands)); t.wrapOn(c,696,200); t.drawOn(c,30,69)
    c.setFont('Helvetica',8.5)
    for i,line in enumerate(note.split('\n')): c.drawString(30,43-i*13,line)
    c.save()
    subprocess.run(['pdftoppm','-singlefile','-r','180','-png',str(path),str(path.with_suffix(''))],check=True,capture_output=True)

counts = []
for r, c in order:
    d = primary[(primary.region == r) & (primary.contrast == c)].set_index('assay')
    counts.append([str(int(d.loc[a, direction])) for a in ['RNA','ATAC'] for direction in ['n_up','n_down']])
summary_figure('F03_PR_vs_UR_DEG_DAR_counts', 'PR versus UR: primary DEG and DAR counts',
    'Animal-level pseudobulk results, separately in BLA and pPC; three animals per condition',
    ['RNA up', 'RNA down', 'ATAC up', 'ATAC down'], counts,
    'BH FDR < 0.05 and |log2 fold change| >= 0.5. Up: PR > UR; down: PR < UR.\nZero significant DARs does not establish unchanged chromatin. Summary of saved results; no models were rerun.')

categories = ['Upregulated', 'Downregulated', 'Non-DEG']
dar_values = []; missing = set()
selected = rates[rates.contrast.isin(contrasts)]
assert len(selected) == 12 and not selected.duplicated(['region','contrast','category']).any()
assert selected.n_DAR.eq(0).all() and selected.n_genes_with_DAR.eq(0).all()
for i, (r, c) in enumerate(order):
    d = selected[(selected.region == r) & (selected.contrast == c)].set_index('category')
    row = []
    for j, cat in enumerate(categories):
        z = d.loc[cat]
        if z.n_tested_peaks == 0:
            row.append('Not estimable\n(no DEGs)'); missing.add((i,j))
        else:
            row.append(f'{int(z.n_DAR):,} / {int(z.n_tested_peaks):,} peaks\n({int(z.n_genes_with_DAR):,} / {int(z.n_genes_with_tested_peaks):,} genes)')
    dar_values.append(row)
summary_figure('F07_PR_vs_UR_DARs_by_DEG_class', 'PR versus UR: DARs by RNA gene class',
    'DARs / tested peaks assigned to each gene class; parentheses: genes with a DAR / genes with tested peaks',
    ['Upregulated DEGs', 'Downregulated DEGs', 'Non-DEGs'], dar_values,
    'All four primary contrasts have zero DARs; enrichment estimates are not informative. Empty DEG classes are not 0% rates.\nPeak-to-gene assignments are proximity annotations. Non-DEG means RNA FDR >= 0.05, not proven equivalence.', missing)

figures += [('F03', groups[1], 'PR_vs_UR_DEG_DAR_counts', 'Primary DEG/DAR count summary, drawn from saved results'),
            ('F07', groups[1], 'PR_vs_UR_DARs_by_DEG_class', 'DAR counts and denominators by DEG class, drawn from saved results')]
figures.sort()
writer = PdfWriter()
for number, folder, stem, title in figures:
    if number.startswith('F'):
        path = out/folder/f'{number}_{stem}.pdf'
        assert len(PdfReader(path).pages) == 1
        writer.append(str(path), outline_item=f'{number}: {title}')
writer.add_metadata({'/Title':'SOC reviewer core figures', '/Subject':'Accessibility, Fos-stratified PR/UR comparisons and all-DEG versus GO motifs'})
writer.write(out/'Core_figures.pdf'); writer.close()
assert len(PdfReader(out/'Core_figures.pdf').pages) == 8

companions = [
    (f'{groups[0]}/by_DEG_direction/F02_PR_accessibility_by_DEG_direction', 'Animal points grouped by gene class'),
    (f'{groups[0]}/pooled_DEGs/F02_PR_pooled_DEG_accessibility', 'Four-column comparison with upregulated and downregulated DEGs pooled'),
]
volcano = out/'05_accessibility_volcano_plots'
has_volcanoes = (volcano/'README.md').is_file()
index = ['# Figures for the reviewer core requirements', '',
    'Start with [Core_figures.pdf](Core_figures.pdf): eight figures in reviewer-response order, with PDF bookmarks. Each individual figure is also available as a PDF and PNG. S01-S03 are additional normalization checks.', '',
    *(['[Accessibility volcano plots](05_accessibility_volcano_plots/README.md) show the six primary ATAC contrasts. [P-value overview](05_accessibility_volcano_plots/V07_Accessibility_volcano_overview.pdf) · [FDR overview](05_accessibility_volcano_plots/V08_Accessibility_volcano_FDR_overview.pdf)', ''] if has_volcanoes else []),
    '| Reviewer request | Folder / figures |', '| --- | --- |',
    f'| Average accessibility over upregulated, downregulated and non-DEGs in Fos+ and Fos- neurons | [01: Fos+ versus Fos- within PR]({groups[0]}/), F01-F02 |',
    f'| PR versus UR within each Fos population; compare DARs across DEG classes | [02: PR versus UR]({groups[1]}/), F03-F07 |',
    f'| Motifs in peaks linked to all Fos+/Fos- DEGs versus GO-selected genes | [03: All-DEG versus GO motifs]({groups[2]}/), F08 |',
    f'| Supporting normalization checks | [04: Normalization]({groups[3]}/), S01-S03 |',
    *(['| Peak-level differential accessibility | [05 Volcano plots](05_accessibility_volcano_plots/README.md), V01-V08 |'] if has_volcanoes else []), '',
    'The eight core figures include BLA and pPC. The motif foreground is based on the Fos+ versus Fos- comparison within PR.', '',
    '## Figure index', '', '| ID | Figure | PDF | PNG |', '| --- | --- | --- | --- |']
for number, folder, stem, title in figures:
    base = f'{folder}/{number}_{stem}'
    index.append(f'| {number} | {title} | [PDF]({base}.pdf) | [PNG]({base}.png) |')
    if number == 'F02':
        for path, description in companions:
            index.append(f'| F02 companion | {description} | [PDF]({path}.pdf) | [PNG]({path}.png) |')
index += ['', '## Reading the figures', '',
    '- F02 shows upregulated DEGs, downregulated DEGs and non-DEGs in Fos+ neurons, then in Fos- neurons, separately for BLA and pPC. BLA had zero downregulated RNA DEGs. Each bar averages three animals, and open squares mark the single Fos+ nucleus from 02BLA.',
    '- The user confirmed that each library_id represents one animal. Each animal contributes separate Fos-positive and Fos-negative summaries from distinct nuclei. The existing RNA/ATAC model includes an animal block to account for this shared origin; it does not match individual nuclei. The model and source values were retained.',
    '- F02 brackets give the two-sided P values for upregulated or downregulated DEGs versus non-DEGs within each Fos group. Regional tests give equal weight to Fos+ and Fos- within each animal. [Six column means](source_tables/F02_six_column_means.tsv) · [Within-Fos statistics](source_tables/F02_direct_DEG_vs_nonDEG_CPM.tsv) · [Regional and interaction statistics](source_tables/F02_regional_DEG_vs_nonDEG_tests.tsv)',
    '- The four-column companion pools both DEG directions. [Pooled means and tests](source_tables/F02_pooled_DEG_vs_nonDEG_by_Fos.tsv) · [Pooled regional tests](source_tables/F02_pooled_DEG_regional_tests.tsv) · [Archived ratio figure](' + groups[0] + '/F02_PR_FosPositive_vs_FosNegative_relative_accessibility.pdf)',
    '- F04 and F05 show the corresponding mean accessibility for PR versus UR within each Fos population. F06 shows the within-sample log-ratio for Fos-negative neurons. CPM scales depend on the library normalization.',
    '- Empty categories mean no genes met the DEG thresholds. Neither region has primary PR/UR DEGs in Fos+ cells, and pPC has none in Fos- cells. BLA Fos- has 30 upregulated and 660 downregulated DEGs.',
    '- F03 and F07 summarize the existing primary tables; they are new figures, not new analyses. All four primary PR/UR contrasts have zero DARs. The upregulated-versus-non-DEG enrichment test is consequently uninformative, rather than evidence of equivalence.',
    '- F07 uses only peaks tested in ATAC and assigned to genes tested in the matching RNA contrast. Thus its mapped-gene denominators differ from the total DEG counts in F03.',
    '- F08 includes the primary pseudobulk rows, exploratory SCT cell-level rows, and the historical GO set rerun with comparable controls. Prioritize the pseudobulk all-DEG and GO-subset rows; SCT rows do not provide independent animal replication.',
    '- For all pseudobulk DEGs, AP-1 enrichment remains significant versus genomic controls in both regions, but not versus accessible-peak controls. Separate q values do not directly test whether two gene sets differ.',
    '- Primary gene classes use BH FDR < 0.05 and |log2FC| >= 0.5; non-DEGs have RNA FDR >= 0.05. Proximity annotation does not establish regulatory linkage. Sparse Fos+ sampling remains a limitation, including one BLA PR animal represented by one Fos+ cell.', '',
    '## Provenance and scope', '',
    'Seven existing figures were copied from `results/reviewer_revision_20261108/plots/`. F01 and F02 use the saved animal-level ATAC values. [plot_reviewer_accessibility.R](plot_reviewer_accessibility.R) builds F01, and [plot_fos_deg_class_means.R](plot_fos_deg_class_means.R) builds the direct F02 comparison and statistics. F03 and F07 use saved summary tables.', '',
    '[source_tables/](source_tables/) contains the original result and sample-support tables and the derived F02 statistics. In `analysis_summary.tsv`, `analysis = all_cells` identifies the primary animal-level models. `AP1_summary.tsv` also retains historical-background rows.', '',
    'The folder contains actual files and can be copied or shared independently. [manifest.json](manifest.json) records original paths and SHA256 checksums; [verification.json](verification.json) records the collection checks. Collection script: `scripts/collect_reviewer_core_figures.py` (a copy is included here).', '',
    'No RNA/ATAC models or motif tests were rerun. Trajectory, footprinting and whole-peak motif figures are outside these three requests and are not included.', '']
(out/'README.md').write_text('\n'.join(index))
for script in [Path(__file__), Path('scripts/plot_reviewer_accessibility.R'), Path('scripts/plot_fos_deg_class_means.R')]:
    shutil.copy2(script, out/script.name)
    copied.append({'source':str(script), 'destination':script.name, 'sha256':digest(script)})
for item in copied:
    assert digest(Path(item['source'])) == digest(out/item['destination']) == item['sha256']
individuals = [out/folder/f'{number}_{stem}' for number, folder, stem, _ in figures] + [out/path for path, _ in companions]
for stem in individuals:
    assert len(PdfReader(stem.with_suffix('.pdf')).pages) == 1
    with Image.open(stem.with_suffix('.png')) as img:
        img.verify()
verification = {'status':'PASS', 'figures':len(individuals), 'core_figures':8, 'normalization_figures':3,
    'copied_existing_figures':7, 'redrawn_unconnected_figures':2, 'animals_per_region':3,
    'statistical_design_status':'User confirmed one animal per library_id; existing animal block retained; individual nuclei are not matched',
    'new_summary_figures_from_existing_tables':2, 'individual_PDFs':len(individuals), 'individual_PNGs':len(individuals),
    'combined_PDF_pages':8, 'source_tables':len(tables)+6, 'copied_files_hash_verified':len(copied),
    'archived_ratio_figures':1, 'F02_measure':'mean TMM-adjusted ATAC CPM',
    'F02_direction_specific_companion':1, 'F02_pooled_companion':1,
    'F02_column_order':['upregulated Fos+', 'downregulated Fos+', 'non-DEG Fos+', 'upregulated Fos-', 'downregulated Fos-', 'non-DEG Fos-'],
    'F02_region_panels':['BLA', 'pPC'], 'F02_regional_test':'equal weight for Fos groups within each animal',
    'original_sources_unchanged':True, 'models_refit':False}
if has_volcanoes:
    volcano_count = len(list(volcano.glob('V*.pdf')))
    verification['volcano_figures'] = volcano_count
    for key in ('figures', 'individual_PDFs', 'individual_PNGs'):
        verification[key] += volcano_count
(out/'verification.json').write_text(json.dumps(verification, indent=2)+'\n')
manifest = {'source_base':'project root', 'destination_base':str(out), 'copied_files':copied,
    'files':[{'path':str(p.relative_to(out)), 'bytes':p.stat().st_size, 'sha256':digest(p)}
             for p in sorted(out.rglob('*')) if p.is_file() and p.name not in {'manifest.json', '.DS_Store'}]}
(out/'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
print(json.dumps(verification, indent=2))
print(out)
