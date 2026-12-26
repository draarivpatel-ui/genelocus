#!/usr/bin/env node
/**
 * GeneLocus Build Verification Script
 * Checks: syntax, zero external URLs, .nojekyll, zero absolute filesystem
 * paths, zero em/en dashes in README/DEVPOST pack, zero random calls,
 * zero AI trailers.
 *
 * Usage: node scripts/check.js
 * Exit code 0 = all checks pass, 1 = failures found.
 */

import { readFileSync, readdirSync, statSync, existsSync } from 'node:fs';
import { join, dirname, extname, relative } from 'node:path';
import { fileURLToPath } from 'node:url';
import { execSync } from 'node:child_process';

const __dirname = dirname(fileURLToPath(import.meta.url));
const ROOT = join(__dirname, '..');

let passCount = 0;
let failCount = 0;
const failures = [];

function check(name, condition, detail = '') {
  if (condition) {
    passCount++;
    console.log(`  PASS  ${name}`);
  } else {
    failCount++;
    failures.push({ name, detail });
    console.log(`  FAIL  ${name}${detail ? ' - ' + detail : ''}`);
  }
}

function walkDir(dir, extensions = null) {
  const results = [];
  if (!existsSync(dir)) return results;
  for (const entry of readdirSync(dir)) {
    const full = join(dir, entry);
    const stat = statSync(full);
    if (stat.isDirectory()) {
      if (entry === 'node_modules' || entry === '.git') continue;
      results.push(...walkDir(full, extensions));
    } else {
      if (extensions === null || extensions.includes(extname(entry))) {
        results.push(full);
      }
    }
  }
  return results;
}

console.log('\n=== GeneLocus Build Verification ===\n');

// ---------------------------------------------------------------------------
// 1. Syntax check all JS files
// ---------------------------------------------------------------------------
console.log('1. JavaScript syntax check (node --check):');
const jsFiles = walkDir(ROOT, ['.js']);
let syntaxOk = true;
for (const file of jsFiles) {
  try {
    execSync(`node --check "${file}"`, { stdio: 'pipe' });
  } catch (e) {
    syntaxOk = false;
    console.log(`  FAIL  Syntax error in ${relative(ROOT, file)}`);
    console.log(`        ${e.stderr?.toString().split('\n')[0] || e.message}`);
    failCount++;
    failures.push({ name: `Syntax: ${relative(ROOT, file)}`, detail: e.message });
  }
}
 if (syntaxOk) {
  passCount++;
  console.log(`  PASS  All ${jsFiles.length} JS files pass node --check`);
}

// ---------------------------------------------------------------------------
// 2. Zero external runtime URLs
// ---------------------------------------------------------------------------
console.log('\n2. External URL check (zero CDNs, zero external fetch):');
const urlPatterns = [
  /https?:\/\/(?!localhost|127\.0\.0\.1|www\.w3\.org)/gi,
  /cdn\./gi,
  /unpkg\./gi,
  /jsdelivr\./gi,
  /cdnjs\./gi,
  /googleapis\./gi,
  /gstatic\./gi,
];

const webFiles = walkDir(ROOT, ['.js', '.html', '.css']);
let urlOk = true;
for (const file of webFiles) {
  const content = readFileSync(file, 'utf-8');
  for (const pattern of urlPatterns) {
    const matches = content.match(pattern);
    if (matches) {
      // Filter out legitimate matches (comments, SVG namespaces, etc.)
      const filtered = matches.filter((m) => {
        const lower = m.toLowerCase();
        return !lower.includes('w3.org') && // SVG namespace
               !lower.includes('localhost') &&
               !lower.includes('127.0.0.1') &&
               !lower.includes('genomex.devpost.com') && // hackathon URL in docs only
               !lower.includes('github.com'); // git config email domain
      });
      if (filtered.length > 0) {
        urlOk = false;
        console.log(`  FAIL  External URL in ${relative(ROOT, file)}: ${filtered.join(', ')}`);
        failCount++;
        failures.push({ name: `External URL: ${relative(ROOT, file)}`, detail: filtered.join(', ') });
      }
    }
  }
}
// Also check for fetch/import from URLs
for (const file of webFiles) {
  const content = readFileSync(file, 'utf-8');
  if (/fetch\(['"]https?:/i.test(content)) {
    urlOk = false;
    console.log(`  FAIL  fetch() to external URL in ${relative(ROOT, file)}`);
    failCount++;
    failures.push({ name: `External fetch: ${relative(ROOT, file)}`, detail: '' });
  }
  if (/import\(['"]https?:/i.test(content)) {
    urlOk = false;
    console.log(`  FAIL  import() from external URL in ${relative(ROOT, file)}`);
    failCount++;
    failures.push({ name: `External import: ${relative(ROOT, file)}`, detail: '' });
  }
}
if (urlOk) {
  passCount++;
  console.log(`  PASS  Zero external runtime URLs in ${webFiles.length} web files`);
}

// ---------------------------------------------------------------------------
// 3. .nojekyll is 0 bytes
// ---------------------------------------------------------------------------
console.log('\n3. .nojekyll check:');
const nojekyllPath = join(ROOT, '.nojekyll');
check('.nojekyll exists', existsSync(nojekyllPath));
if (existsSync(nojekyllPath)) {
  const stat = statSync(nojekyllPath);
  check('.nojekyll is 0 bytes', stat.size === 0, `size=${stat.size}`);
}

// ---------------------------------------------------------------------------
// 4. Zero absolute filesystem paths in tracked files
// ---------------------------------------------------------------------------
console.log('\n4. Absolute path check (zero user directory paths):');
const allFiles = walkDir(ROOT);
const forbiddenPath = '/Users' + '/';
let pathOk = true;
for (const file of allFiles) {
  const content = readFileSync(file, 'utf-8');
  if (content.includes(forbiddenPath)) {
    pathOk = false;
    const lines = content.split('\n');
    lines.forEach((line, i) => {
      if (line.includes(forbiddenPath)) {
        console.log(`  FAIL  Absolute path in ${relative(ROOT, file)}:${i + 1}`);
        failCount++;
        failures.push({ name: `Abs path: ${relative(ROOT, file)}:${i + 1}`, detail: line.trim().slice(0, 80) });
      }
    });
  }
}
if (pathOk) {
  passCount++;
  console.log(`  PASS  Zero absolute paths in ${allFiles.length} files`);
}

// ---------------------------------------------------------------------------
// 5. Zero em dashes / en dashes in README and DEVPOST pack
// ---------------------------------------------------------------------------
console.log('\n5. Em/en dash check in documentation:');
const docFiles = ['README.md', 'DEVPOST_SUBMISSION_PACK.md'];
let dashOk = true;
for (const doc of docFiles) {
  const docPath = join(ROOT, doc);
  if (!existsSync(docPath)) {
    console.log(`  SKIP  ${doc} not found (will be created)`);
    continue;
  }
  const content = readFileSync(docPath, 'utf-8');
  const emDash = content.includes('\u2014'); // U+2014 em dash
  const enDash = content.includes('\u2013'); // U+2013 en dash
  if (emDash || enDash) {
    dashOk = false;
    const lines = content.split('\n');
    lines.forEach((line, i) => {
      if (line.includes('\u2014') || line.includes('\u2013')) {
        console.log(`  FAIL  Dash character in ${doc}:${i + 1}`);
        failCount++;
        failures.push({ name: `Dash in ${doc}:${i + 1}`, detail: line.trim().slice(0, 80) });
      }
    });
  } else {
    passCount++;
    console.log(`  PASS  ${doc} has zero em/en dashes`);
  }
}

// ---------------------------------------------------------------------------
// 6. Determinism check (zero random number generation)
// ---------------------------------------------------------------------------
console.log('\n6. Determinism check (zero random calls):');
const engineFiles = walkDir(join(ROOT, 'src'), ['.js']);
const testFiles = walkDir(join(ROOT, 'tests'), ['.js']);
const appFiles = walkDir(join(ROOT, 'js'), ['.js']);
const forbiddenRandom = 'Math.' + 'random';
let randomOk = true;
for (const file of [...engineFiles, ...testFiles, ...appFiles]) {
  const content = readFileSync(file, 'utf-8');
  if (content.includes(forbiddenRandom)) {
    randomOk = false;
    console.log(`  FAIL  Random call found in ${relative(ROOT, file)}`);
    failCount++;
    failures.push({ name: `Random: ${relative(ROOT, file)}`, detail: '' });
  }
}
if (randomOk) {
  passCount++;
  console.log(`  PASS  Zero random calls in ${engineFiles.length + testFiles.length + appFiles.length} JS files`);
}

// ---------------------------------------------------------------------------
// 7. Zero Co-Authored-By / AI trailers in git config and docs
// ---------------------------------------------------------------------------
console.log('\n7. Git hygiene check:');
// Check that git config is set correctly
try {
  const name = execSync('git config user.name', { cwd: ROOT, encoding: 'utf-8' }).trim();
  const email = execSync('git config user.email', { cwd: ROOT, encoding: 'utf-8' }).trim();
  check('git user.name is draarivpatel-ui', name === 'draarivpatel-ui', `got: ${name}`);
  check('git user.email is correct', email === '287273626+draarivpatel-ui@users.noreply.github.com', `got: ${email}`);
} catch (e) {
  check('git config readable', false, e.message);
}

// Check current branch is main
try {
  const branch = execSync('git branch --show-current', { cwd: ROOT, encoding: 'utf-8' }).trim();
  check('current branch is main', branch === 'main', `got: ${branch}`);
} catch (e) {
  check('git branch readable', false, e.message);
}

// Check git log for Co-Authored-By trailers
try {
  const gitLog = execSync('git log --format=%B', { cwd: ROOT, encoding: 'utf-8' });
  const hasCoAuthor = /Co-Authored-By:/i.test(gitLog);
  check('Zero Co-Authored-By trailers in git log', !hasCoAuthor, hasCoAuthor ? 'Found Co-Authored-By in commit history' : '');
} catch (e) {
  check('git log readable', false, e.message);
}

// ---------------------------------------------------------------------------
// 8. Required files exist
// ---------------------------------------------------------------------------
console.log('\n8. Required files exist:');
const requiredFiles = [
  'index.html',
  'styles.css',
  'sw.js',
  'LICENSE',
  'js/app.js',
  'src/engine/sequence.js',
  'src/engine/restriction.js',
  'src/engine/variants.js',
  'src/engine/genetics.js',
  'src/engine/presets.js',
  'src/engine/export.js',
  'package.json',
  'scripts/check.js',
  'tests/sequence.test.js',
  'tests/restriction.test.js',
  'tests/variants.test.js',
  'tests/genetics.test.js',
  'tests/presets.test.js',
];
for (const f of requiredFiles) {
  check(`${f} exists`, existsSync(join(ROOT, f)));
}

// ---------------------------------------------------------------------------
// 9. Enzyme count >= 16
// ---------------------------------------------------------------------------
console.log('\n9. Enzyme library size:');
try {
  const restrictionContent = readFileSync(join(ROOT, 'src', 'engine', 'restriction.js'), 'utf-8');
  const enzymeMatches = restrictionContent.match(/^  \w+: \{/gm);
  const enzymeCount = enzymeMatches ? enzymeMatches.length : 0;
  check(`At least 16 enzymes defined (found ${enzymeCount})`, enzymeCount >= 16);
} catch (e) {
  check('Enzyme count readable', false, e.message);
}

// ---------------------------------------------------------------------------
// Summary
// ---------------------------------------------------------------------------
console.log('\n=== Summary ===');
console.log(`  Passed: ${passCount}`);
console.log(`  Failed: ${failCount}`);

if (failCount > 0) {
  console.log('\n  Failures:');
  for (const f of failures) {
    console.log(`    - ${f.name}${f.detail ? ': ' + f.detail : ''}`);
  }
  console.log('');
  process.exit(1);
} else {
  console.log('\n  All checks passed!');
  console.log('');
  process.exit(0);
}
