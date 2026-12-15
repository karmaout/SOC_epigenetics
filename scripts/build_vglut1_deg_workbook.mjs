import assert from "node:assert/strict";
import fs from "node:fs/promises";
import { createRequire } from "node:module";
import os from "node:os";
import path from "node:path";
import { pathToFileURL } from "node:url";

const runtime = path.join(os.homedir(), ".cache/codex-runtimes/codex-primary-runtime/dependencies/node");
const loader = createRequire(path.join(runtime, "package.json"));
const { SpreadsheetFile, Workbook } = await import(pathToFileURL(loader.resolve("@oai/artifact-tool")).href);

const root = path.resolve(process.argv[2] ?? "results/VGLUT1_DEG");
const qa = process.argv[3] ?? await fs.mkdtemp(path.join(os.tmpdir(), "vglut1-deg-workbook-"));
await fs.mkdir(qa, { recursive: true });
const book = Workbook.create();
const summary = book.worksheets.add("Summary");

async function readTsv(name) {
  const contents = await fs.readFile(path.join(root, name), "utf8");
  const [header, ...lines] = contents.trimEnd().split(/\r?\n/);
  const fields = header.split("\t");
  return lines.map(line => {
    const values = line.split("\t");
    assert.equal(values.length, fields.length, name);
    return Object.fromEntries(fields.map((key, i) => [key, values[i]]));
  });
}

function number(value) {
  assert.ok(value !== "" && Number.isFinite(Number(value)), String(value));
  return Number(value);
}

const resultsColumns = [
  ["gene", "Gene", 205], ["region", "Region", 82], ["contrast", "Contrast", 110],
  ["logFC", "Log2 fold change", 136, "0.000"], ["logCPM", "Mean log2 CPM", 135, "0.000"],
  ["F", "QL F statistic", 121, "0.000"], ["PValue", "Raw P value", 120, "0.000E+00"],
  ["FDR", "BH FDR", 116, "0.000000"], ["mean_CPM_paired", "Paired mean CPM", 146, "#,##0.000"],
  ["mean_CPM_unpaired", "Unpaired mean CPM", 161, "#,##0.000"], ["DEG_status", "DEG call", 111]
];
const animalColumns = [
  ["region", "Region", 82], ["contrast", "Contrast", 110], ["library_id", "Animal library", 125],
  ["behavior_group", "Condition", 103], ["n_cells", "VGLUT1 nuclei", 125, "#,##0"],
  ["raw_RNA_counts", "Raw RNA counts", 142, "#,##0"],
  ["filtered_RNA_library_size", "Filtered RNA counts", 157, "#,##0"],
  ["TMM_factor", "TMM factor", 121, "0.000000"],
  ["effective_RNA_library_size", "Effective library size", 164, "#,##0.0"]
];

function headerStyle(range) {
  range.format.font = { name: "Arial", size: 10, bold: true, color: "#FFFFFF" };
  range.format.fill = "#254A58";
  range.format.verticalAlignment = "center";
  range.format.wrapText = true;
  range.format.rowHeightPx = 34;
}

function dataSheet(title, tableName, rows, columns) {
  const sheet = book.worksheets.add(title);
  sheet.showGridLines = false;
  const n = rows.length;
  const values = rows.map(row => columns.map(([key, , , format]) => format ? number(row[key]) : row[key]));
  const area = sheet.getRangeByIndexes(0, 0, n + 1, columns.length);
  area.values = [columns.map(c => c[1]), ...values];
  area.format.font.name = "Arial";
  area.format.font.size = 10;
  for (const [j, [, , width, format]] of columns.entries()) {
    const col = sheet.getRangeByIndexes(0, j, n + 1, 1);
    col.format.columnWidthPx = width;
    if (n) sheet.getRangeByIndexes(1, j, n, 1).setNumberFormat(format ?? "@");
  }
  const table = sheet.tables.add(area, true, tableName);
  table.style = "TableStyleLight1";
  table.showFilterButton = true;
  headerStyle(sheet.getRangeByIndexes(0, 0, 1, columns.length));
  sheet.freezePanes.freezeRows(1);
  return sheet;
}

const meta = await readTsv("DEG_summary.tsv");
const hits = await readTsv("tables/significant_DEGs.tsv");
assert.equal(hits.length, meta.reduce((n, m) => n + number(m.up) + number(m.down), 0));
dataSheet("Significant DEGs", "SignificantGenes", hits, resultsColumns);
for (const [i, m] of meta.entries()) {
  const title = m.region + " " + m.contrast;
  const rows = await readTsv("tables/" + title.replaceAll(" ", "_") + ".tsv");
  assert.equal(rows.length, number(m.genes_tested));
  dataSheet(title, "GeneResults" + (i + 1), rows, resultsColumns);
}
const animals = await readTsv("animal_libraries.tsv");
assert.equal(animals.length, 24);
dataSheet("Animals", "AnimalLibraries", animals, animalColumns);

summary.showGridLines = false;
const base = summary.getRange("A1:I19");
base.format.font = { name: "Arial", size: 11, color: "#263B43" };
[83, 110, 98, 108, 119, 85, 85, 111, 123].forEach((width, j) => {
  summary.getRangeByIndexes(0, j, 19, 1).format.columnWidthPx = width;
});
function summaryLine(row, value) {
  const r = summary.getRange("A" + row + ":I" + row);
  r.merge();
  summary.getRange("A" + row).values = [[value]];
  r.format.verticalAlignment = "center";
  return r;
}
const title = summaryLine(2, "Differential gene expression in VGLUT1 neurons");
title.format.font = { name: "Arial", size: 19, bold: true, color: "#183B4B" };
title.format.rowHeightPx = 36;
const sub = summaryLine(3, "Animal-level RNA pseudobulk in BLA and posterior piriform cortex");
sub.format.font.italic = true;
sub.format.rowHeightPx = 23;
const head = summary.getRange("A5:I5");
head.values = [["Region", "Contrast", "Paired animals", "Unpaired animals", "Genes tested",
                "Up", "Down", "Total DEGs", "Lowest BH FDR"]];
headerStyle(head);
for (const [i, m] of meta.entries()) {
  const r = 6 + i;
  const source = "'" + m.region + " " + m.contrast + "'!";
  const end = number(m.genes_tested) + 1;
  summary.getRange("A" + r + ":D" + r).values = [[m.region, m.contrast, number(m.animals_paired), number(m.animals_unpaired)]];
  summary.getRange("E" + r + ":I" + r).formulas = [[
    "=COUNT(" + source + "D2:D" + end + ")",
    "=COUNTIF(" + source + "K2:K" + end + ', "Up")',
    "=COUNTIF(" + source + "K2:K" + end + ', "Down")',
    "=SUM(F" + r + ":G" + r + ")", "=MIN(" + source + "H2:H" + end + ")"
  ]];
}
summary.getRange("C6:H9").setNumberFormat("#,##0");
summary.getRange("I6:I9").setNumberFormat("0.000000");
summary.getRange("A6:I9").format.rowHeightPx = 24;
const notes = summaryLine(11, "Reading the results");
notes.format.font.bold = true;
notes.format.rowHeightPx = 27;
[
  "Acquisition compares PA with UA. Retrieval compares PR with UR. Positive fold change means higher RNA in PA or PR.",
  "Genes were tested separately in each region and phase using three independent animals per behavioral group.",
  "Raw RNA counts were summed by animal, filtered with edgeR filterByExpr, and TMM-normalized for each six-animal fit.",
  "Up and Down require BH FDR < 0.05 and an absolute log2 fold change of at least 0.5. BH covers all tested genes in that contrast.",
  "The four contrast sheets include every tested gene. Mean CPM is the arithmetic mean of the three TMM-normalized animal values.",
  "The Animals sheet lists the same animal libraries and VGLUT1 nuclei used for the all-VGLUT1 DAR comparisons.",
  "Inputs are BLA_VGLUT1.rds and PC_VGLUT1.rds (RNA counts layer). Robust edgeR quasi-likelihood F-tests used edgeR 4.8.2."
].forEach((line, i) => { summaryLine(12 + i, line).format.rowHeightPx = 23; });

book.recalculate();
for (const [i, m] of meta.entries()) {
  const r = i + 6;
  const [tested, up, down, total, minFdr] = summary.getRange("E" + r + ":I" + r).values[0];
  assert.deepEqual([tested, up, down, total], [number(m.genes_tested), number(m.up), number(m.down), number(m.up) + number(m.down)]);
  assert.ok(Math.abs(minFdr - number(m.min_FDR)) < 1e-12);
}
const check = await book.inspect({ kind: "table", range: "Summary!A5:I9", include: "values,formulas",
                                    tableMaxRows: 5, tableMaxCols: 9, maxChars: 5000 });
await fs.writeFile(path.join(qa, "summary-check.ndjson"), check.ndjson);
for (const [sheetName, range] of [["Summary", "A1:I18"], ["Significant DEGs", "A1:K7"],
                                  ["pPC PA vs UA", "A1:K6"], ["Animals", "A1:I7"]]) {
  const image = await book.render({ sheetName, range, scale: 1, format: "png" });
  await fs.writeFile(path.join(qa, sheetName + ".png"), new Uint8Array(await image.arrayBuffer()));
}
const workbookName = "VGLUT1_DEG_statistics.xlsx";
const file = await SpreadsheetFile.exportXlsx(book);
await file.save(path.join(qa, workbookName));
await fs.copyFile(path.join(qa, workbookName), path.join(root, workbookName));
console.log("Verified and exported four complete contrast sheets,", hits.length, "significant genes and", animals.length, "animal libraries.");
