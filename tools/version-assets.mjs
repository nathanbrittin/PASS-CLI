// Move the code of a built site into a folder named after its content, so that a
// browser cannot combine cached files of one release with new files of another.
//
//   node tools/version-assets.mjs <site directory>
//
// Changes the directory in place: run it last, on the copy that is published. The
// pages still find `css/` at its old place, which the generated attribution page uses.
import { createHash } from 'node:crypto';
import { cpSync, existsSync, mkdirSync, readdirSync, readFileSync, renameSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';

const FOLDERS = ['css', 'js', 'pkg', 'vendor'];

const site = process.argv[2];
if (!site) throw new Error('usage: node tools/version-assets.mjs <site directory>');
if (existsSync(join(site, 'v'))) throw new Error(`${site} is versioned already`);

const hash = createHash('sha256');
for (const folder of FOLDERS) {
  const files = readdirSync(join(site, folder), { recursive: true, withFileTypes: true })
    .filter((entry) => entry.isFile())
    .map((entry) => join(entry.parentPath, entry.name))
    .sort();
  if (!files.length) throw new Error(`${folder} is empty`);
  for (const file of files) {
    const content = readFileSync(file);
    hash.update(`${file.slice(site.length).replaceAll('\\', '/')}\n${content.length}\n`).update(content);
  }
}
const version = `v/${hash.digest('hex').slice(0, 12)}`;

const page = join(site, 'index.html');
const html = readFileSync(page, 'utf8');
const versioned = html.replace(/\b(href|src)="(css|js)\//g, `$1="${version}/$2/`);
for (const needed of ['/css/app.css"', '/js/app.js"']) {
  if (!versioned.includes(version + needed)) throw new Error(`${page} does not load ${needed.slice(1, -1)}`);
}

mkdirSync(join(site, version), { recursive: true });
for (const folder of FOLDERS) {
  const target = join(site, version, folder);
  if (folder === 'css') cpSync(join(site, folder), target, { recursive: true });
  else renameSync(join(site, folder), target);
}
writeFileSync(page, versioned);
console.log(version);
