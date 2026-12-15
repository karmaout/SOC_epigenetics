import fs from 'node:fs/promises';
import path from 'node:path';
import assert from 'node:assert/strict';
import sharp from 'sharp';
import { chromium } from 'playwright';
import { Workbook, SpreadsheetFile } from '@oai/artifact-tool';

const work = process.argv[2];
const data = JSON.parse(await fs.readFile(path.join(work, 'table_data.json'), 'utf8'));
const out = data.output_dir;
const workbook = Workbook.create();
const names = ['BLA all peaks', 'pPC all peaks', 'BLA DEG genomic', 'pPC DEG genomic', 'BLA DEG accessible', 'pPC DEG accessible'];
const sheets = names.map(name => workbook.worksheets.add(name));
const full = workbook.worksheets.add('Full results');
const fields = Object.keys(data.records[0]);
// A typographic exponent prevents renderers from coercing numeric-looking strings to zero.
const superscript = { '-': '⁻', '+': '⁺', '0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴', '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹' };
const formatP = p => p.replace(/e([+-]?\d+)$/, (_, power) => ' × 10' + [...power].map(c => superscript[c]).join(''));
const headers = ['Table ID', 'Region', 'Gene set', 'Background', 'HOMER rank', 'Full motif model', 'Consensus',
  'P value (HOMER)', 'Log P (natural)', 'q (HOMER reported)', 'Target hits', 'Target (%)',
  'Background hits (weighted)', 'Background (%)', 'Target input', 'Target retained',
  'Background retained', 'Figure 5A model', 'Source table'];
assert.equal(fields.length, headers.length);
const values = data.records.map(record => fields.map(field => {
  if (field === 'p_HOMER') return formatP(record[field]);
  if (field === 'target_percent' || field === 'background_percent') return record[field] / 100;
  return record[field];
}));
const last = values.length + 1;
full.getRange(`A1:S${last}`).values = [headers, ...values];
full.showGridLines = false;
full.getRange(`A1:S${last}`).format.font = { name: 'Arial', size: 10, color: '#202020' };
full.getRange(`A1:S${last}`).format.rowHeightPx = 24;
full.getRange(`A1:S${last}`).format.columnWidthPx = 130;
full.getRange(`A1:S${last}`).format.verticalAlignment = 'center';
full.getRange('A1:S1').format.rowHeightPx = 46;
full.getRange('A1:S1').format.wrapText = true;
full.getRange('A1:S1').format.font.bold = true;
full.getRange('A1:S1').format.horizontalAlignment = 'center';
full.getRange(`A1:A${last}`).format.columnWidthPx = 355;
full.getRange(`B1:B${last}`).format.columnWidthPx = 65;
full.getRange(`C1:C${last}`).format.columnWidthPx = 170;
full.getRange(`D1:E${last}`).format.columnWidthPx = 100;
full.getRange(`F1:F${last}`).format.columnWidthPx = 520;
full.getRange(`G1:G${last}`).format.columnWidthPx = 205;
full.getRange(`S1:S${last}`).format.columnWidthPx = 780;
full.getRange(`H2:H${last}`).setNumberFormat('@');
full.getRange(`J2:J${last}`).setNumberFormat('[=0]"<0.00005";0.0000');
full.getRange(`L2:L${last}`).setNumberFormat('0.00%');
full.getRange(`N2:N${last}`).setNumberFormat('0.00%');
full.getRange(`K2:K${last}`).setNumberFormat('#,##0.0');
full.getRange(`M2:M${last}`).setNumberFormat('#,##0.0');
full.getRange(`O2:Q${last}`).setNumberFormat('#,##0');
const sourceTable = full.tables.add(`A1:S${last}`, true, 'AllMotifResults');
sourceTable.style = 'TableStyleLight1';
full.freezePanes.freezeRows(1);

const logos = new Map();
for (const t of data.tables) {
  for (const row of t.rows) {
    if (logos.has(row.logo)) continue;
    const src = path.join(out, row.logo);
    const png = src.replace(/\.svg$/, '.png');
    // HOMER SVGs omit the namespace; adding it leaves their original geometry unchanged.
    const svg = (await fs.readFile(src, 'utf8')).replace('<svg ', '<svg xmlns="http://www.w3.org/2000/svg" ');
    await sharp(Buffer.from(svg), { density: 384 }).flatten({ background: '#ffffff' }).png().toFile(png);
    const bytes = await fs.readFile(png);
    logos.set(row.logo, `data:image/png;base64,${bytes.toString('base64')}`);
  }
}

// Print the archived HTML table itself. Its native SVGs remain vector artwork in the PDF.
const browser = await chromium.launch({ channel: 'chrome' });
const layouts = [];
try {
  const page = await browser.newPage({ viewport: { width: 1156, height: 1050 } });
  await page.emulateMedia({ media: 'print' });
  for (const t of data.tables) {
    await page.setContent(await fs.readFile(path.join(work, t.id + '.html'), 'utf8'));
    await page.evaluate(() => document.fonts.ready);
    const layout = await page.locator('table').evaluate(table => {
      const headers = Array.from(table.tHead.rows[0].cells);
      const rows = Array.from(table.tBodies[0].rows);
      return {
        height: Math.ceil(table.getBoundingClientRect().bottom + 28),
        widths: headers.map(c => Math.ceil(c.getBoundingClientRect().width)),
        headerHeight: Math.ceil(table.tHead.getBoundingClientRect().height),
        rowHeights: rows.map(r => Math.ceil(r.getBoundingClientRect().height)),
        logos: rows.map(r => {
          const box = r.querySelector('svg').getBoundingClientRect();
          return { w: Math.round(box.width), h: Math.round(box.height) };
        }),
        textRows: rows.map(r => Array.from(r.cells).filter((_, i) => i !== 1).map(c => c.textContent.trim())),
        hasCaption: table.caption !== null,
      };
    });
    assert.equal(layout.hasCaption, false);
    for (const [j, row] of t.rows.entries()) {
      assert.deepEqual(layout.textRows[j], [String(j + 1), row.motif, row.p_HOMER, row.q_display,
        row.target_percent.toFixed(2) + '%', row.background_percent.toFixed(2) + '%']);
    }
    await page.pdf({ path: path.join(out, 'individual_tables', t.id + '.pdf'),
      width: '1156px', height: (layout.height + 2) + 'px', printBackground: true, displayHeaderFooter: false });
    layouts.push(layout);
  }
} finally {
  await browser.close();
}

for (const [i, sheet] of sheets.entries()) {
  const t = data.tables[i], layout = layouts[i], lastRow = t.rows.length + 1;
  const tableRange = sheet.getRange('A1:G' + lastRow);
  sheet.showGridLines = false;
  tableRange.format.font = { name: 'Arial', size: 12, color: '#000000' };
  tableRange.format.verticalAlignment = 'center';
  const widths = layout.widths.map((width, j) => Math.max(width, [55, 0, 265, 107, 115, 90, 110][j]));
  widths.forEach((w, j) => { sheet.getRangeByIndexes(0, j, lastRow, 1).format.columnWidthPx = w; });
  const header = sheet.getRange('A1:G1');
  header.values = [t.headers];
  header.format.fill = '#F2F2F2';
  header.format.font.bold = true;
  header.format.wrapText = true;
  header.format.rowHeightPx = Math.max(layout.headerHeight, 51);
  header.format.borders = { bottom: { style: 'medium', color: '#000000' } };
  sheet.getRange('A2:A' + lastRow).format.font.bold = true;
  sheet.getRange('A2:A' + lastRow).format.horizontalAlignment = 'center';
  sheet.getRange('C2:C' + lastRow).format.wrapText = true;
  sheet.getRange('D2:G' + lastRow).format.horizontalAlignment = 'right';
  sheet.getRange('D2:D' + lastRow).setNumberFormat('@');
  sheet.getRange('E2:E' + lastRow).setNumberFormat('[=0]"<0.00005";0.0000');
  sheet.getRange('F2:G' + lastRow).setNumberFormat('0.00%');
  for (const [j, row] of t.rows.entries()) {
    const n = j + 2, src = row.source_row, height = Math.max(layout.rowHeights[j], 72);
    const band = sheet.getRange('A' + n + ':G' + n);
    band.format.rowHeightPx = height;
    band.format.borders = { bottom: { style: n === lastRow ? 'medium' : 'thin', color: n === lastRow ? '#000000' : '#DDDDDD' } };
    sheet.getRange('A' + n).values = [[row.display_rank]];
    const nameRef = "'Full results'!F" + src;
    const wrappedName = '=SUBSTITUTE(SUBSTITUTE(' + nameRef + ',"-ChIP-","-"&CHAR(10)&"ChIP-"),"-DAP-","-"&CHAR(10)&"DAP-")';
    sheet.getRange('C' + n + ':G' + n).formulas = [[wrappedName, ...['H', 'J', 'L', 'N'].map(col => "='Full results'!" + col + src)]];
    const size = layout.logos[j];
    sheet.images.add({ dataUrl: logos.get(row.logo), anchor: { from: { row: n - 1, col: 1,
      rowOffsetPx: (height - size.h) / 2, colOffsetPx: (widths[1] - size.w) / 2 },
      extent: { widthPx: size.w, heightPx: size.h } } });
  }
}

const firstTarget = full.getRange('L' + data.tables[0].rows[0].source_row);
const original = firstTarget.values[0][0];
firstTarget.values = [[original + 0.01]];
assert(Math.abs(sheets[0].getRange('F2').values[0][0] - original - 0.01) < 1e-12);
firstTarget.values = [[original]];
workbook.recalculate();
for (let i = 0; i < data.tables.length; i++) {
  for (let j = 0; j < data.tables[i].rows.length; j++) {
    const expected = data.tables[i].rows[j];
    const actual = sheets[i].getRange(`C${j+2}:G${j+2}`).values[0];
    assert.equal(actual[0].replaceAll('\n', ''), expected.motif);
    assert.deepEqual(actual.slice(1), [formatP(expected.p_HOMER), expected.q_HOMER_reported, expected.target_percent/100, expected.background_percent/100]);
  }
}
const check = await workbook.inspect({ kind: 'match', searchTerm: '#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A|#NUM!|#NULL!|#SPILL!|#CALC!', options: { useRegex: true, maxResults: 20 }, maxChars: 1500 });
await fs.writeFile(path.join(out, 'qa/workbook_formula_check.txt'), check.ndjson);
for (let i = 0; i < sheets.length; i++) {
  const preview = await workbook.render({ sheetName: names[i], range: `A1:G${data.tables[i].rows.length+1}`, scale: 1.25, format: 'png' });
  await fs.writeFile(path.join(out, `qa/workbook_${i+1}.png`), new Uint8Array(await preview.arrayBuffer()));
}
for (const [name, range] of [['models', 'A1:J12'], ['statistics', 'H1:R12']]) {
  const preview = await workbook.render({ sheetName: 'Full results', range, scale: 1, format: 'png' });
  await fs.writeFile(path.join(out, `qa/full_results_${name}.png`), new Uint8Array(await preview.arrayBuffer()));
}
const output = await SpreadsheetFile.exportXlsx(workbook);
await output.save(path.join(out, 'HOMER_motif_tables.xlsx'));
await fs.rename(path.join(out, 'HOMER_motif_tables.xlsx.inspect.ndjson'), path.join(work, 'workbook_export.inspect.ndjson'));
console.log('Verified 75 manuscript rows linked to 6,294 full results. Exported six PDFs and the workbook.');
