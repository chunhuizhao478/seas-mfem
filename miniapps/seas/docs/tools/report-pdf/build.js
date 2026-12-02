// Build a SEAS-MFEM report PDF from an HTML body file.
// Usage: node build.js <src.html> <out.pdf> [--macros macros.json] [--chrome /path/to/chrome]
// <M>...</M> is display math, <m>...</m> inline math (KaTeX). Styling is style.css next to this script.
const fs = require('fs');
const path = require('path');
const katex = require('katex');
const { chromium } = require('playwright-core');

const args = process.argv.slice(2);
const opt = (k) => { const i = args.indexOf(k); return i >= 0 ? args.splice(i, 2)[1] : undefined; };
const macrosFile = opt('--macros');
let chrome = opt('--chrome');
const [srcPath, outPath] = args;
if (!srcPath || !outPath) { console.error('usage: node build.js src.html out.pdf [--macros m.json] [--chrome path]'); process.exit(1); }

const macros = { '\\avg': '\\{\\!\\{#1\\}\\!\\}', '\\jump': '[\\![#1]\\!]' };
if (macrosFile) Object.assign(macros, JSON.parse(fs.readFileSync(macrosFile, 'utf8')));
const render = (tex, display) => katex.renderToString(tex, { displayMode: display, throwOnError: true, strict: false, macros });

let src = fs.readFileSync(srcPath, 'utf8');
src = src.replace(/<M>([\s\S]*?)<\/M>/g, (_, t) => render(t, true));
src = src.replace(/<m>([\s\S]*?)<\/m>/g, (_, t) => render(t, false));
const title = ((src.match(/<h1>([\s\S]*?)<\/h1>/) || [])[1] || 'Report').replace(/<[^>]+>/g, '');

const here = __dirname;
const fontDir = 'file://' + path.join(here, 'node_modules/katex/dist/fonts/');
const katexCss = fs.readFileSync(path.join(here, 'node_modules/katex/dist/katex.min.css'), 'utf8').replace(/url\(fonts\//g, 'url(' + fontDir);
const css = fs.readFileSync(path.join(here, 'style.css'), 'utf8');
const html = `<!doctype html><html><head><meta charset="utf-8"><title>${title}</title><style>${katexCss}\n${css}</style></head><body>${src}</body></html>`;
// Written next to the source so relative <img src> paths resolve.
const htmlPath = path.join(path.dirname(path.resolve(srcPath)), path.basename(srcPath, '.html') + '.rendered.html');
fs.writeFileSync(htmlPath, html);

if (!chrome) {
  const root = '/opt/pw-browsers';
  const hit = fs.existsSync(root) && fs.readdirSync(root).filter((d) => /^chromium-\d+$/.test(d)).sort().pop();
  if (hit) chrome = path.join(root, hit, 'chrome-linux/chrome');
}
(async () => {
  const browser = await chromium.launch(chrome ? { executablePath: chrome } : {});
  const page = await browser.newPage();
  await page.goto('file://' + htmlPath);
  await page.evaluate(() => document.fonts.ready);
  await page.pdf({ path: outPath, format: 'Letter', printBackground: true, margin: { top: '18mm', bottom: '18mm', left: '18mm', right: '18mm' } });
  await browser.close();
  fs.unlinkSync(htmlPath);
  console.log('wrote', outPath);
})();
