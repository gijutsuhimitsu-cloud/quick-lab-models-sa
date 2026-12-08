// SPDX-License-Identifier: MIT
// テストを全部回す。node tests/check.cjs（models/nmr-assign/ で。Node 18 以上）
'use strict';
const { spawnSync } = require('child_process'), path = require('path');
let bad = 0;
for (const t of ['test_molgroups', 'test_assign', 'test_student', 'test_core', 'test_entry']) {
  const r = spawnSync(process.execPath, [path.join(__dirname, t + '.cjs')], { encoding: 'utf8' });
  const lines = (r.stdout || '').trim().split('\n'), ng = lines.filter(l => l.startsWith('NG'));
  console.log((r.status === 0 ? 'ok   ' : 'NG   ') + t + '（' + lines.filter(l => /^(ok|NG) /.test(l)).length + ' 項目）');
  ng.forEach(l => console.log('       ' + l));
  if (r.status !== 0) { bad++; if (r.stderr) console.log(r.stderr.split('\n').slice(0, 5).join('\n')); }
}
console.log(bad ? '\n失敗 ' + bad + ' 本' : '\n全部合った');
process.exit(bad ? 1 : 0);
