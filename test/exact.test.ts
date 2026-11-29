/**
 * v0.5.0 — the noncentral t CDF, the exact (noncentral-t) interval for Cohen's
 * d and the non-inferiority test built on it.
 *
 * ORACLE: test/oracle/anchors.py
 *
 * The anchors live in sections F (effect_size) and G (noncentral_t) of the
 * oracle. The reference CDF there is scipy.stats.nct, which shares no code with
 * the Algorithm AS 243 port in src/math.ts, and the oracle's --check also
 * cross-checks scipy against a quadrature of the defining integral, so two
 * implementations of the same series cannot agree on the same bug.
 *
 * Tolerances are deliberate: the point estimates and one-sided p-values come
 * from the central t distribution and match the oracle to 1e-12, while the
 * inverted interval carries AS 243's own truncation (it stops when the Poisson
 * weights are exhausted), which shows up as ~1e-6 in the bound — an order of
 * magnitude coarser than the printed precision, so 1e-5 is the honest bar.
 *
 * @module dsh-probstat/test/exact
 */

import { describe, expect, it } from 'vitest'
import { buildProbstatTools } from '../src/tools.ts'
import { effectSize } from '../src/core.ts'
import { noncentralTCdf, noncentralTIsApproximate, tCdf } from '../src/math.ts'

/** Lossless-JSON discipline: no object may carry a key whose value is undefined. */
function assertNoUndefined(value: unknown, path = 'root'): void {
  if (value === undefined) throw new Error(`undefined live key at ${path}`)
  if (Array.isArray(value)) {
    value.forEach((item, index) => assertNoUndefined(item, `${path}[${index}]`))
  } else if (value !== null && typeof value === 'object') {
    for (const [key, item] of Object.entries(value as Record<string, unknown>)) {
      assertNoUndefined(item, `${path}.${key}`)
    }
  }
}

/** Build args with only the keys that were actually provided (args-side lossless JSON). */
function pick(entries: Record<string, unknown>): Record<string, unknown> {
  const out: Record<string, unknown> = {}
  for (const [key, value] of Object.entries(entries)) {
    if (value !== undefined) out[key] = value
  }
  return out
}

const tools = buildProbstatTools()
const executeEffect = tools.effect_size.execute as (args: Record<string, unknown>) => Promise<Record<string, unknown>>
const renderEffect = tools.effect_size.output.render as (args: unknown, value: unknown) => Array<{ type: string; text: string }>

const CORE = { mean1: 5.2, mean2: 4.6, sd1: 1.1, sd2: 0.9, n1: 12, n2: 15 }

describe('noncentralTCdf (AS 243)', () => {
  it('collapses to the central t when the noncentrality is zero', () => {
    for (const [t, df] of [[0.5, 10], [-2, 3], [1.9, 100], [-0.25, 2]] as const) {
      expect(noncentralTCdf(t, df, 0)).toBeCloseTo(tCdf(t, df), 14)
    }
  })

  it('satisfies the sign symmetry F(t; ncp) = 1 - F(-t; -ncp)', () => {
    for (const [t, df, ncp] of [[1.3, 12, 2.5], [-0.7, 5, -1.5], [3.1, 25, 0.6]] as const) {
      expect(noncentralTCdf(t, df, ncp)).toBeCloseTo(1 - noncentralTCdf(-t, df, -ncp), 12)
    }
  })

  it('falls as the noncentrality grows (mass moves right)', () => {
    let previous = 1
    for (const ncp of [-4, -2, 0, 2, 4]) {
      const current = noncentralTCdf(1, 15, ncp)
      expect(current).toBeLessThan(previous)
      previous = current
    }
  })

  it('reproduces the reference CDF (oracle section G, scipy.stats.nct)', () => {
    // values: test/oracle/anchors.py  === G noncentral_t ===
    // Two different algorithms (AS 243 here, CDFLIB/XSF in scipy) cannot be
    // bit-exact: the twin series stops when its Poisson weights are exhausted,
    // so the measured agreement is an ABSOLUTE ~7e-8 across this grid while the
    // relative error grows in the far tail (6e-5 at CDF 1e-3). The interval
    // inverts at 0.025/0.975, where the absolute bar is what matters.
    const grid: Array<[number, number, number, number]> = [
      [0.5, 10, 1, 0.30528023262174375],
      [-1.2, 10, 2, 0.0010689935848850508],
      [3, 25, 0.6, 0.9857019261442267],
      [-0.4, 2, -3, 0.9953044037762407],
      [2, 1000, 6, 3.2142744212481156e-5],
    ]
    for (const [t, df, ncp, reference] of grid) {
      const got = noncentralTCdf(t, df, ncp)
      expect(Math.abs(got - reference)).toBeLessThan(1e-7)
    }
  })

  it('switches to the normal approximation past |ncp| = 37.62 and stays a proper CDF there', () => {
    // The series starts at exp(-ncp^2/2), which underflows beyond ~37.6.
    expect(noncentralTIsApproximate(37)).toBe(false)
    expect(noncentralTIsApproximate(-37.6)).toBe(false)
    expect(noncentralTIsApproximate(38)).toBe(true)
    expect(noncentralTIsApproximate(-80)).toBe(true)
    const below = noncentralTCdf(40, 25, 39)
    const above = noncentralTCdf(40, 25, 41)
    expect(below).toBeGreaterThanOrEqual(0)
    expect(above).toBeLessThanOrEqual(1)
    expect(above).toBeLessThan(below)
  })
})

describe('effect_size — exact interval and non-inferiority (v0.5.0)', () => {
  it('inverts the noncentral t CDF for the interval (oracle section F)', () => {
    const r = effectSize(CORE)
    expect(r.valid).toBe(true)
    expect(r.intervalMethod).toBe('noncentral-t')
    expect(r.cohensD!).toBeCloseTo(0.6042446208830712, 12)
    expect(r.lower!).toBeCloseTo(-0.17866185027059603, 5)
    expect(r.upper!).toBeCloseTo(1.3756663057035219, 5)
    // The normal approximation stays visible for comparison, and it is what
    // `confidence_interval` style readers may already have in their notes.
    expect(r.normalLower!).toBeCloseTo(-0.17176580141103837, 7)
    expect(r.normalUpper!).toBeCloseTo(1.3802550431771807, 7)
    // Hedges g interval is the d interval on the corrected scale.
    expect(r.hedgesGLower!).toBeCloseTo(r.lower! * r.correction!, 15)
    expect(r.hedgesGUpper!).toBeCloseTo(r.upper! * r.correction!, 15)
    assertNoUndefined(r)
  })

  it('is wider than the normal approximation at small n and nearly equal at large n', () => {
    const tiny = effectSize({ mean1: 1, mean2: 0, sd1: 1, sd2: 1, n1: 2, n2: 2 })
    expect(tiny.valid).toBe(true)
    expect(tiny.lower!).toBeCloseTo(-1.249461188217903, 5)
    expect(tiny.upper!).toBeCloseTo(3.07129932916676, 5)
    // df = 2: the normal approximation is visibly too narrow.
    expect(tiny.upper! - tiny.lower!).toBeGreaterThan(tiny.normalUpper! - tiny.normalLower!)

    const large = effectSize({ mean1: 1, mean2: 0, sd1: 1, sd2: 1, n1: 200, n2: 200 })
    expect(large.lower!).toBeCloseTo(0.7915022293143678, 6)
    expect(large.upper!).toBeCloseTo(1.2073747829737411, 6)
    // n = 200 per group: the two routes almost agree, which is the point of
    // reporting both — the shortcut is only wrong where it matters.
    expect(Math.abs(large.lower! - large.normalLower!)).toBeLessThan(0.002)
  })

  it('keeps the interval exactly symmetric when d = 0', () => {
    // With no effect the noncentral t is symmetric, so the exact bounds must
    // mirror each other — a good check that the inversion is not one-sided.
    const r = effectSize({ mean1: 4, mean2: 4, sd1: 1, sd2: 1, n1: 20, n2: 20 })
    expect(r.cohensD).toBe(0)
    expect(r.lower!).toBeCloseTo(-0.6197950323045619, 6)
    expect(r.upper!).toBeCloseTo(0.6197950323045621, 6)
    expect(Math.abs(r.lower! + r.upper!)).toBeLessThan(1e-9)
  })

  it('honours intervalMethod: "normal" and labels the result', () => {
    const r = effectSize({ ...CORE, intervalMethod: 'normal' })
    expect(r.valid).toBe(true)
    expect(r.intervalMethod).toBe('normal-approximation')
    expect(r.lower!).toBeCloseTo(r.normalLower!, 15)
    expect(r.upper!).toBeCloseTo(r.normalUpper!, 15)
    expect(String(r.note)).toContain('normal approximation')

    const bad = effectSize({ ...CORE, intervalMethod: 'bootstrap' })
    expect(bad.valid).toBe(false)
    expect(String(bad.error)).toContain('intervalMethod')
  })

  it('runs the one-sided non-inferiority test against -margin', async () => {
    const r = await executeEffect(pick({ ...CORE, nonInferiorityMargin: 0.2 }))
    expect(r.valid).toBe(true)
    // One-sided p equals the t tail by definition; the oracle recomputes it.
    expect(r.nonInferiorityP as number).toBeCloseTo(0.0239557948978647, 12)
    expect(r.nonInferiorityMargin).toBe(0.2)
    expect(r.nonInferior).toBe(true)
    expect(String(r.note)).toContain('non-inferiority')
    // The equivalence test was NOT requested, so its fields must be absent
    // rather than false/0 — "no answer" is not "the answer is no".
    expect('tostP' in r).toBe(false)
    expect('equivalent' in r).toBe(false)
    assertNoUndefined(r)

    // A margin small enough to be within sampling noise must fail: the same
    // data cannot establish "not worse than 0.02" at df = 25.
    const strict = await executeEffect(pick({ ...CORE, nonInferiorityMargin: 0.02 }))
    expect(strict.nonInferior).toBe(false)
    expect(strict.nonInferiorityP as number).toBeGreaterThan(0.05)
    assertNoUndefined(strict)
  })

  it('rejects a non-positive non-inferiority margin', async () => {
    const zero = await executeEffect(pick({ ...CORE, nonInferiorityMargin: 0 }))
    expect(zero.valid).toBe(false)
    expect(String(zero.error)).toContain('nonInferiorityMargin')

    const negative = await executeEffect(pick({ ...CORE, nonInferiorityMargin: -0.2 }))
    expect(negative.valid).toBe(false)
    expect(String(negative.error)).toContain('nonInferiorityMargin')
  })

  it('runs equivalence and non-inferiority together, reporting both decisions', async () => {
    const r = await executeEffect(pick({
      mean1: 0.05, mean2: 0, sd1: 1, sd2: 1, n1: 50, n2: 50,
      equivalenceMargin: 0.5, nonInferiorityMargin: 0.3,
    }))
    expect(r.valid).toBe(true)
    expect(r.equivalent).toBe(true)
    expect(r.nonInferior).toBe(true)
    expect(r.tostP as number).toBeCloseTo(0.013342613569096846, 12)
    expect(r.nonInferiorityP as number).toBeCloseTo(0.04162414879535814, 12)
    const note = String(r.note)
    expect(note).toContain('equivalence')
    expect(note).toContain('non-inferiority')
    assertNoUndefined(r)
  })

  it('renders the interval method and the non-inferiority decision', async () => {
    const value = await executeEffect(pick({ ...CORE, nonInferiorityMargin: 0.2 }))
    const [block] = renderEffect({}, value)
    expect(block.text).toContain('interval (noncentral-t)')
    expect(block.text).toContain('normal-approximation interval')
    expect(block.text).toContain('non-inferiority against -0.2')
    expect(block.text).toContain('decision: non-inferior')

    const strict = await executeEffect(pick({ ...CORE, nonInferiorityMargin: 0.02 }))
    const [strictBlock] = renderEffect({}, strict)
    expect(strictBlock.text).toContain('decision: non-inferiority not established')

    const failed = renderEffect({}, { valid: false, error: 'boom' })
    expect(failed[0].text).toContain('effect_size failed: boom')
  })
})
