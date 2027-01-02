// Optional figure renderer. Input is the laboratory's numerical canvas test.
// node tests/experiments.cjs --graphics | node tools/resolution_figure.cjs docs/resolution.png
const fs = require('node:fs');
const sharp = require('sharp');
const width = 1200;
const height = 882;
const left = '#efb37a',
  right = '#72d9ee',
  ink = '#f4f5f7',
  gray = '#a7b3c2';
const text = (x, y, label, size, fill = ink, anchor = 'start', weight = 400) =>
  '<text x="' +
  x +
  '" y="' +
  y +
  '" font-size="' +
  size +
  '" fill="' +
  fill +
  '" font-weight="' +
  weight +
  '" text-anchor="' +
  anchor +
  '">' +
  label +
  '</text>';
const line = (x, y, x2, y2, stroke, w = 1) =>
  '<line x1="' +
  x +
  '" y1="' +
  y +
  '" x2="' +
  x2 +
  '" y2="' +
  y2 +
  '" stroke="' +
  stroke +
  '" stroke-width="' +
  w +
  '"/>';
async function build(samples, destination) {
  if (samples.length !== 5 || !destination || fs.existsSync(destination))
    throw Error('Expected five nominal views and a new PNG path');
  const images = [];
  let svg =
    '<svg xmlns="http://www.w3.org/2000/svg" width="' +
    width +
    '" height="' +
    height +
    '" font-family="Helvetica, Arial, sans-serif">';
  svg += '<rect width="100%" height="100%" fill="#10151e"/>';
  svg += text(38, 43, 'LIGHTCONE     /     PERIODIC MAXWELL', 16, right, 'start', 550);
  svg += text(1160, 43, 'Nominal material   ·   Fixed drive', 17, gray, 'end');
  svg += text(36, 97, 'Three changes of winner in three refinement steps', 38, ink, 'start', 600);
  svg +=
    text(40, 143, 'Cutoff', 17, gray) +
    text(145, 143, 'Left material', 17, gray) +
    text(360, 143, 'Right material', 17, gray);
  svg +=
    text(607, 143, 'Higher absorbed power', 17, gray) +
    text(1160, 143, 'Right − left', 17, gray, 'end');
  svg += line(38, 158, 1160, 158, '#374150');
  const axis = 814,
    scale = 64;
  for (const [j, info] of samples.entries()) {
    const y = 169 + j * 126;
    for (let side = 0; side < 2; side++) {
      const raw = Buffer.from(info[side === 0 ? 'left' : 'right'], 'base64');
      if (raw.length !== 320 * 200 * 4) throw Error('Incorrect field shape');
      const png = await sharp(raw, { raw: { width: 320, height: 200, channels: 4 } })
        .resize(185, 116)
        .png()
        .toBuffer();
      images.push({ input: png, left: side === 0 ? 145 : 360, top: y });
    }
    const gap = Number(info.label[4].replace('−', '-'));
    if (!gap) throw Error('Invalid power');
    const color = gap < 0 ? left : right;
    svg += text(40, y + 68, j === 4 ? '∞' : String(111 + j), j === 4 ? 36 : 26);
    svg += line(607, y + 60, 1021, y + 60, '#35404d');
    svg += line(axis, y + 60, axis + scale * gap, y + 60, color, 14);
    svg +=
      '<circle cx="' +
      (axis + scale * gap) +
      '" cy="' +
      (y + 60) +
      '" r="7" fill="' +
      color +
      '"/>';
    svg += text(1161, y + 68, info.label[4], 22, color, 'end', 550);
  }
  svg += line(axis, 170, axis, 786, '#8795a5');
  svg += text(606, 803, 'Left leads', 16, left) + text(1021, 803, 'Right leads', 16, right, 'end');
  svg += line(38, 817, 1160, 817, '#374150');
  svg += text(38, 854, 'Simulated loss density, same plane and scale', 17, gray);
  svg +=
    '<defs><linearGradient id="r"><stop stop-color="#101925"/><stop offset=".25" stop-color="#224870"/><stop offset=".5" stop-color="#218eaa"/><stop offset=".75" stop-color="#82dbd5"/><stop offset="1" stop-color="#f7df9d"/></linearGradient></defs>';
  svg +=
    text(407, 854, '0', 16, gray, 'end') +
    '<rect x="416" y="843" width="109" height="9" rx="3" fill="url(#r)"/>' +
    text(534, 854, '32+', 16, gray);
  svg += text(1160, 854, '∞   Continuous periodic equations', 17, gray, 'end') + '</svg>';
  await sharp(Buffer.from(svg)).composite(images).png().toFile(destination);
}
build(JSON.parse(fs.readFileSync(0, 'utf8')), process.argv[2]).catch((e) => {
  console.error(e.message);
  process.exitCode = 1;
});
