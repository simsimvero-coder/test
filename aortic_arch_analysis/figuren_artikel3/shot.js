const { chromium } = require('playwright'); const fs = require('fs');
(async () => { const b = await chromium.launch();
for (const f of ['figure1_practice','figure2_arrest_duration','figure3_nadir_temperature','figure4_forest_within_centre']) { const p = await b.newPage({ deviceScaleFactor: 2 }); const s = fs.readFileSync(f + '.svg', 'utf8');
  await p.setContent('<html><body style="margin:0;background:#fff">' + s + '</body></html>'); const el = await p.$('svg'); await el.screenshot({ path: f + '.png' }); await p.close(); }
await b.close(); })();
