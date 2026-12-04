// @vitest-environment node
import { readFile } from 'node:fs/promises';
import { expect, test } from 'vitest';
import * as utils from '@/components/controls/utils/utils.js';
import MsAssociation from './msAssociation.jsx';

function closeTo(actual, expected, tolerance = 1e-10) {
  expect(Number.isFinite(actual)).toBe(true);
  expect(Math.abs(actual - expected)).toBeLessThanOrEqual(tolerance);
}

function exposureRows(x, y) {
  return x.flatMap((exposure, i) => [
    { sample: `sample-${i}`, signatureName: 'SBS7a', exposure },
    { sample: `sample-${i}`, signatureName: 'SBS2', exposure: y[i] },
  ]);
}

function annotation(plot) {
  return plot.layout.annotations[0].text;
}

test('round supports scientific notation and preserves decimal rounding', () => {
  expect(utils.round(1.6525311544709337e-19, 3)).toBe(0);
  expect(utils.round(1.65e-19, 21)).toBe(1.65e-19);
  expect(utils.round(1.005, 2)).toBe(1.01);
  expect(utils.round(-1.1480147617436247, 2)).toBe(-1.15);
  expect(utils.round(1e25, 2)).toBe(1e25);
  expect(utils.round(1e308, 2)).toBe(1e308);
  expect(utils.round(Infinity, 2)).toBe(Infinity);
});

test('Pearson statistic, two-sided p, and Fisher-z CI match R cor.test', () => {
  const stats = utils.calculatePearson([1, 2, 3, 4, 5], [2, 1, 4, 3, 6]);
  closeTo(stats.pcorr, 0.8219949365267864);
  closeTo(stats.statistic, 2.5);
  closeTo(stats.pValue, 0.08770664700806559);
  closeTo(stats.CILower, -0.2193433574707815);
  closeTo(stats.CIUpper, 0.987852453504985);
});

test('Spearman handles tied ranks and matches R asymptotic p', () => {
  const stats = utils.calculateSpearman([0, 0, 0, 1, 2, 2], [1, 0, 0, 2, 2, 3]);
  closeTo(stats.rho, 0.9057894597833128);
  closeTo(stats.pValue, 0.01289535007704897);
  // R cor.test(rank(x), rank(y)) provides the approximate Fisher-z interval.
  closeTo(stats.CILower, 0.3557171776825835);
  closeTo(stats.CIUpper, 0.9897683843103593);
});

test('Sherlock screenshot regression: correct Spearman rho and p', async () => {
  const text = await readFile(
    new URL(
      '../../../../../public/assets/exampleInput/Sherlock_SBS96_exposure.txt',
      import.meta.url
    ),
    'utf8'
  );
  const [header, ...rows] = text
    .trim()
    .split(/\r?\n/)
    .map((row) => row.split('\t'));
  const x = rows.map((row) => Number(row[header.indexOf('SBS7a')]));
  const y = rows.map((row) => Number(row[header.indexOf('SBS2')]));
  const stats = utils.calculateSpearman(
    x.map((v) => Math.log10(v + 1)),
    y.map((v) => Math.log10(v + 1))
  );
  expect(stats.n).toBe(260);
  closeTo(stats.rho, -0.066023545147264);
  closeTo(stats.pValue, 0.2888599995130595);
  const textAnnotation = annotation(
    MsAssociation(exposureRows(x, y), 'SBS7a', 'SBS2')
  );
  expect(textAnnotation).toMatch(/Pearson:.*p = 0\.252/);
  expect(textAnnotation).toMatch(/Spearman:.*p \(approx\.\) = 0\.289/);
  expect(textAnnotation).not.toMatch(/NaN|Infinity/);
});

test('constant inputs return unavailable statistics for both methods', () => {
  for (const constant of [0, 0.1]) {
    for (const [x, y] of [
      [Array(38).fill(constant), Array.from({ length: 38 }, (_, i) => i)],
      [Array.from({ length: 38 }, (_, i) => i), Array(38).fill(constant)],
      [Array(38).fill(constant), Array(38).fill(constant)],
    ]) {
      const pearson = utils.calculatePearson(x, y);
      const spearman = utils.calculateSpearman(x, y);
      for (const stats of [pearson, spearman]) {
        expect(stats.reason).toMatch(/no variation/);
        expect(stats.pValue).toBe(null);
        expect(stats.CILower).toBe(null);
        expect(stats.CIUpper).toBe(null);
      }
      expect(pearson.pcorr).toBe(null);
      expect(spearman.rho).toBe(null);
    }
  }
});

test('PCAWG screenshot pattern: 38 zero SBS7a exposures show an explanation', () => {
  const data = exposureRows(
    Array(38).fill(0),
    Array.from({ length: 38 }, (_, i) => i)
  );
  const plot = MsAssociation(data, 'SBS7a', 'SBS2');
  const text = annotation(plot);
  expect(text).toMatch(
    /Pearson: N\/A \(one or both signatures have no variation\)/
  );
  expect(text).toMatch(
    /Spearman: N\/A \(one or both signatures have no variation\)/
  );
  expect(text).toMatch(/n<sub>pairs<\/sub> = 38/);
  expect(text).not.toMatch(/NaN|Infinity/);
  expect(plot.traces.every((trace) => trace.mode !== 'lines')).toBe(true);
});

test('very small nonzero p values stay in scientific notation', () => {
  const x = Array.from({ length: 30 }, (_, i) => i + 1);
  const y = x.map((v, i) => v + (i % 2 ? 0.75 : -0.75));
  const text = annotation(MsAssociation(exposureRows(x, y), 'SBS7a', 'SBS2'));
  expect(text).toMatch(/p = \d\.\d{2}e-\d+/);
  expect(text).toMatch(/p \(approx\.\) = \d\.\d{2}e-\d+/);
  expect(text).not.toMatch(/NaN|Infinity|p = 0[, ]/);
});

test('perfect positive and negative correlation do not produce NaN', () => {
  for (const y of [
    [0, 1, 2, 3],
    [3, 2, 1, 0],
  ]) {
    for (const calculate of [utils.calculatePearson, utils.calculateSpearman]) {
      const stats = calculate([0, 1, 2, 3], y);
      const r = stats.pcorr ?? stats.rho;
      expect(Math.abs(r)).toBe(1);
      expect(stats.pValue).toBe(0);
      expect(stats.CILower).toBe(r);
      expect(stats.CIUpper).toBe(r);
    }
  }
  const plot = MsAssociation(
    exposureRows([0, 1, 3, 7], [0, 1, 3, 7]),
    'SBS7a',
    'SBS2'
  );
  expect(annotation(plot)).toMatch(/t<sub>Student<\/sub> = ∞/);
  expect(annotation(plot)).toMatch(/p = &lt; 0\.001/);
  expect(annotation(plot)).not.toMatch(/NaN|Infinity/);
});

test('empty, single-sample, and both-signatures-filtered plots explain missing statistics', () => {
  const plots = [
    MsAssociation([], 'SBS7a', 'SBS2'),
    MsAssociation(exposureRows([1], [2]), 'SBS7a', 'SBS2'),
    MsAssociation(exposureRows([0, 0], [1, 2]), 'SBS7a', 'SBS2', true),
  ];
  for (const plot of plots) {
    expect(annotation(plot)).toMatch(
      /at least two paired samples are required/
    );
    expect(annotation(plot)).not.toMatch(/NaN|Infinity/);
  }
});

test('two pairs have no test or CI; three pairs have a test but no CI', () => {
  for (const calculate of [utils.calculatePearson, utils.calculateSpearman]) {
    const two = calculate([0, 1], [1, 2]);
    expect(two.pValue).toBe(null);
    expect(two.CILower).toBe(null);
    expect(two.testReason).toMatch(/three/);
    expect(two.ciReason).toMatch(/four/);
    const three = calculate([0, 1, 2], [1, 0, 2]);
    closeTo(three.pValue, 2 / 3, 1e-8);
    expect(three.CILower).toBe(null);
    expect(three.ciReason).toMatch(/four/);
  }
  for (const data of [
    exposureRows([0, 1], [1, 2]),
    exposureRows([0, 1, 2], [1, 0, 2]),
  ]) {
    expect(annotation(MsAssociation(data, 'SBS7a', 'SBS2'))).not.toMatch(
      /NaN|Infinity/
    );
  }
});

test('invalid and mismatched correlation inputs fail with clear errors', () => {
  for (const calculate of [utils.calculatePearson, utils.calculateSpearman]) {
    expect(() => calculate([1, 2], [1])).toThrow(/same number/);
    expect(() => calculate([1, NaN], [1, 2])).toThrow(/finite numeric/);
    expect(() => calculate([1, 2], [1, Infinity])).toThrow(/finite numeric/);
  }
});
