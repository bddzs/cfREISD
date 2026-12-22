export const features = {dyads: 'Reference CpGs', islands: 'CpG islands', promoters: 'Gene promoters'};
const keys = Object.keys(features);
const width = 920;
const ink = '#19392f';
const muted = '#48665c';
const green = '#227451';
const number = new Intl.NumberFormat('en-US');
const percentage = new Intl.NumberFormat('en-US', {maximumSignificantDigits: 4});

export function formatPercent(value) {
  return percentage.format(value) + '%';
}

function escapeText(value) {
  return String(value).replace(/[&<>"']/g, char => ({
    '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&apos;'
  })[char]);
}

function text(x, y, value, {size=16, color=ink, align='start', bold=false}={}) {
  return `<text x="${x}" y="${y}" font-size="${size}" fill="${color}" text-anchor="${align}" font-weight="${bold ? 700 : 400}">${escapeText(value)}</text>`;
}

function rect(x, y, w, h, color) {
  return `<rect x="${x}" y="${y}" width="${w}" height="${h}" fill="${color}"/>`;
}

function groupTitle(result) {
  return `${result.assembly} · Depth ≥ ${result.depth} · CpGs per region ≥ ${result.minSites}`;
}

// Place the entire filename in the figure, including names with wide characters.
function wrappedName(name, capacity) {
  const lines = [];
  let line = '', units = 0;
  for (const char of name) {
    const advance = char.charCodeAt(0) > 255 ? 2 : 1;
    if (units + advance > capacity) {
      lines.push(line);
      line = ''; units = 0;
    }
    line += char; units += advance;
  }
  return [...lines, line];
}

function scaledMax(peaks) {
  const peak = peaks.reduce((max, p) => Math.max(max, p), 0);
  if (!peak) return 1;
  const power = 10 ** Math.floor(Math.log10(peak));
  return Math.min(100, [1, 2, 4, 5, 8, 10].find(step => step * power >= peak) * power);
}

function svg(title, height, content) {
  return `<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" role="img"><title>${escapeText(title)}</title>${rect(0, 0, width, height, '#fff')}<g font-family="Arial, sans-serif">${content}</g></svg>`;
}

function singleSample({sample, result}, rates, limit) {
  const title = 'Observed coverage by feature';
  const names = wrappedName(sample, 65);
  const top = 127 + names.length * 21;
  const x0 = 202, extent = 320;
  let content = text(24, 36, title, {size: 25, bold: true});
  names.forEach((line, i) => { content += text(24, 64 + i * 21, line, {size: 16}); });
  content += text(24, top - 57, groupTitle(result), {color: muted, size: 15});
  content += text(24, top - 16, 'Feature', {bold: true});
  content += text(650, top - 16, 'Coverage', {align:'end', bold: true});
  content += text(896, top - 16, 'Covered / total', {align:'end', bold: true});
  for (let i = 0; i <= 4; i++) {
    const x = x0 + extent * i / 4;
    content += rect(x, top - 4, 1, 139, '#d0ded7');
    content += text(x, top + 157, percentage.format(limit * i / 4), {size: 14, align:'middle', color: muted});
  }
  keys.forEach((key, i) => {
    const y = top + 14 + 45 * i;
    content += text(24, y + 15, features[key]);
    content += rect(x0, y, extent * rates[i] / limit, 20, green);
    content += text(650, y + 15, formatPercent(rates[i]), {align:'end', bold:true});
    content += text(896, y + 15, number.format(result.hit[key]) + ' / ' + number.format(result.den[key]), {align:'end'});
  });
  content += text(x0 + extent / 2, top + 184, 'Percentage of reference features covered (%)', {align:'middle', size:15, color:muted});
  return svg(title, top + 205, content);
}

function heatmap(records, rates, limit) {
  const title = 'Coverage across samples and thresholds';
  const firstColumn = 319, cellWidth = 190;
  let content = text(24, 36, title, {size: 25, bold:true});
  content += text(24, 66, 'Shared linear color scale for all cells', {color: muted});
  const palette = t => {
    const start = [244, 248, 245], end = [14, 100, 70];
    return 'rgb(' + start.map((n, i) => Math.round(n + t * (end[i] - n))).join(',') + ')';
  };
  for (let i=0; i<100; i++) content += rect(335 + i * 1.75, 52, 1.8, 13, palette(i/99));
  content += text(328, 65, '0%', {size:14, align:'end'});
  content += text(519, 65, formatPercent(limit), {size:14});
  content += text(24, 109, 'Sample / thresholds', {bold:true});
  keys.forEach((key, i) => { content += text(firstColumn + (i + 0.5) * cellWidth, 109, features[key], {align:'middle', bold:true}); });
  let top = 125;
  records.forEach(({sample, result}, i) => {
    const names = wrappedName(sample, 20);
    const h = names.length * 20 + 37;
    names.forEach((name, j) => { content += text(24, top + 20 + j * 20, name, {size:15}); });
    content += text(24, top + h - 10, groupTitle(result), {color:muted, size:13});
    rates[i].forEach((rate, j) => {
      const proportion = rate / limit;
      const left = firstColumn + j * cellWidth;
      content += rect(left, top, cellWidth - 3, h - 3, palette(proportion));
      content += text(left + cellWidth / 2, top + h / 2 + 4, formatPercent(rate), {
        align:'middle', size:17, bold:true, color:proportion > 0.60 ? '#fff' : '#123d2f'
      });
    });
    top += h;
  });
  return svg(title, top + 20, content);
}

export function coverageChart(records) {
  const rates = records.map(({result}) => keys.map(key => 100 * result.hit[key] / result.den[key]));
  const limit = scaledMax(rates.flat());
  return records.length === 1 ? singleSample(records[0], rates[0], limit) : heatmap(records, rates, limit);
}
