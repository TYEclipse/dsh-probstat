/**
 * dsh-probstat/core — engine functions behind the four tools.
 *
 * Each engine validates its inputs, computes with the math primitives and
 * assembles a result object. Discipline: only assign keys that hold values
 * (lossless-JSON gate), never `{ key: undefined }`.
 *
 * @module dsh-probstat/core
 */

import {
  binomialCdf,
  binomialPmf,
  binomialQuantile,
  exponentialCdf,
  exponentialPdf,
  exponentialQuantile,
  exponentialSurvival,
  fCdf,
  fQuantile,
  geometricCdf,
  geometricPmf,
  geometricQuantile,
  geometricSurvival,
  normalCdf,
  normalPdf,
  normalQuantile,
  noncentralTCdf,
  noncentralTIsApproximate,
  poissonCdf,
  poissonPmf,
  poissonQuantile,
  tCdf,
  tQuantile,
  uniformCdf,
  uniformPdf,
  uniformQuantile,
} from './math.ts'

export type DistKind = 'normal' | 'binomial' | 'poisson' | 'exponential' | 'uniform' | 'geometric'
export type DistOperation = 'pdf' | 'cdf' | 'survival' | 'quantile' | 'stats'

export interface DistCalcResult {
  valid: boolean
  distribution?: string
  operation?: string
  result?: number
  mean?: number
  variance?: number
  sd?: number
  note?: string
  error?: string
}

export interface DistCalcArgs {
  distribution: string
  operation?: string
  x?: number
  q?: number
  n?: number
  p?: number
  lambda?: number
  mean?: number
  sd?: number
  a?: number
  b?: number
}

function isIntFinite(value: number | undefined, min: number): value is number {
  return value !== undefined && Number.isFinite(value) && Number.isInteger(value) && value >= min
}

function inRange(value: number | undefined, lo: number, hi: number): value is number {
  return value !== undefined && Number.isFinite(value) && value >= lo && value <= hi
}

/** Distribution calculator: pdf / cdf / survival / quantile / stats. */
export function distCalc(args: DistCalcArgs): DistCalcResult {
  const dist = args.distribution as DistKind
  const op = (args.operation ?? 'cdf') as DistOperation
  const KNOWN: readonly DistKind[] = ['normal', 'binomial', 'poisson', 'exponential', 'uniform', 'geometric']
  if (!KNOWN.includes(dist)) {
    return { valid: false, error: `unknown distribution "${args.distribution}" (expected one of normal, binomial, poisson, exponential, uniform, geometric)` }
  }
  if (!['pdf', 'cdf', 'survival', 'quantile', 'stats'].includes(op)) {
    return { valid: false, error: `unknown operation "${args.operation}" (expected pdf, cdf, survival, quantile or stats)` }
  }

  const needsX = op === 'pdf' || op === 'cdf' || op === 'survival'
  if (needsX && args.x === undefined) {
    return { valid: false, error: `operation "${op}" requires the x parameter` }
  }
  if (op === 'quantile' && args.q === undefined) {
    return { valid: false, error: 'operation "quantile" requires the q parameter (probability in (0, 1))' }
  }
  if (op === 'quantile' && !inRange(args.q, 0, 1)) {
    return { valid: false, error: `q must lie strictly in (0, 1) (got ${args.q})` }
  }

  const result: DistCalcResult = { valid: true, distribution: dist, operation: op }

  switch (dist) {
    case 'normal': {
      const mean = args.mean ?? 0
      const sd = args.sd ?? 1
      if (!Number.isFinite(mean)) return { valid: false, error: `mean must be a finite number (got ${args.mean})` }
      if (sd === undefined || !Number.isFinite(sd) || sd <= 0) {
        return { valid: false, error: `sd must be a positive number (got ${args.sd})` }
      }
      if (op === 'stats') {
        result.mean = mean
        result.variance = sd * sd
        result.sd = sd
        return result
      }
      if (op === 'pdf') result.result = normalPdf(args.x!, mean, sd)
      else if (op === 'cdf') result.result = normalCdf(args.x!, mean, sd)
      else if (op === 'survival') result.result = 1 - normalCdf(args.x!, mean, sd)
      else result.result = normalQuantile(args.q!, mean, sd)
      return result
    }
    case 'binomial': {
      if (!isIntFinite(args.n, 1)) return { valid: false, error: `n must be an integer >= 1 (got ${args.n})` }
      if (!inRange(args.p, 0, 1)) return { valid: false, error: `p must lie in [0, 1] (got ${args.p})` }
      const n = args.n
      const p = args.p
      if (op === 'stats') {
        result.mean = n * p
        result.variance = n * p * (1 - p)
        result.sd = Math.sqrt(result.variance)
        return result
      }
      if (op === 'quantile') {
        result.result = binomialQuantile(args.q!, n, p)
        result.note = 'quantile = smallest k with P(X <= k) >= q'
        return result
      }
      if (!Number.isInteger(args.x)) {
        return { valid: false, error: `x must be an integer for a binomial distribution (got ${args.x})` }
      }
      if (args.x! < 0 || args.x! > n) {
        return { valid: false, error: `x must lie in [0, n] = [0, ${n}] (got ${args.x})` }
      }
      if (op === 'pdf') result.result = binomialPmf(args.x!, n, p)
      else if (op === 'cdf') result.result = binomialCdf(args.x!, n, p)
      else result.result = 1 - binomialCdf(args.x!, n, p)
      return result
    }
    case 'poisson': {
      if (args.lambda === undefined || !Number.isFinite(args.lambda) || args.lambda < 0) {
        return { valid: false, error: `lambda must be a non-negative number (got ${args.lambda})` }
      }
      const lambda = args.lambda
      if (op === 'stats') {
        result.mean = lambda
        result.variance = lambda
        result.sd = Math.sqrt(lambda)
        return result
      }
      if (op === 'quantile') {
        result.result = poissonQuantile(args.q!, lambda)
        result.note = 'quantile = smallest k with P(X <= k) >= q'
        return result
      }
      if (!Number.isInteger(args.x)) {
        return { valid: false, error: `x must be an integer for a poisson distribution (got ${args.x})` }
      }
      if (args.x! < 0) return { valid: false, error: `x must be >= 0 (got ${args.x})` }
      if (op === 'pdf') result.result = poissonPmf(args.x!, lambda)
      else if (op === 'cdf') result.result = poissonCdf(args.x!, lambda)
      else result.result = 1 - poissonCdf(args.x!, lambda)
      return result
    }
    case 'exponential': {
      if (args.lambda === undefined || !Number.isFinite(args.lambda) || args.lambda <= 0) {
        return { valid: false, error: `lambda (rate) must be a positive number (got ${args.lambda})` }
      }
      const lambda = args.lambda
      if (op === 'stats') {
        result.mean = 1 / lambda
        result.variance = 1 / (lambda * lambda)
        result.sd = 1 / lambda
        return result
      }
      if (op === 'quantile') {
        result.result = exponentialQuantile(args.q!, lambda)
        return result
      }
      if (op === 'pdf') result.result = exponentialPdf(args.x!, lambda)
      else if (op === 'cdf') result.result = exponentialCdf(args.x!, lambda)
      else result.result = exponentialSurvival(args.x!, lambda)
      if (args.x! < 0) result.note = 'x < 0: density 0, P(X <= x) = 0, P(X > x) = 1'
      return result
    }
    case 'uniform': {
      if (args.a === undefined || !Number.isFinite(args.a)) return { valid: false, error: `a must be a finite number (got ${args.a})` }
      if (args.b === undefined || !Number.isFinite(args.b)) return { valid: false, error: `b must be a finite number (got ${args.b})` }
      if (args.a >= args.b) return { valid: false, error: `a must be less than b (got a=${args.a}, b=${args.b})` }
      const a = args.a
      const b = args.b
      if (op === 'stats') {
        result.mean = (a + b) / 2
        result.variance = ((b - a) * (b - a)) / 12
        result.sd = (b - a) / Math.sqrt(12)
        return result
      }
      if (op === 'quantile') {
        result.result = uniformQuantile(args.q!, a, b)
        return result
      }
      if (op === 'pdf') result.result = uniformPdf(args.x!, a, b)
      else if (op === 'cdf') result.result = uniformCdf(args.x!, a, b)
      else result.result = 1 - uniformCdf(args.x!, a, b)
      return result
    }
    case 'geometric': {
      if (!inRange(args.p, 0, 1) || args.p === 0) {
        return { valid: false, error: `p must lie in (0, 1] (got ${args.p})` }
      }
      const p = args.p
      result.note = 'support convention: k = number of failures before the first success (k >= 0)'
      if (op === 'stats') {
        result.mean = (1 - p) / p
        result.variance = (1 - p) / (p * p)
        result.sd = Math.sqrt(1 - p) / p
        return result
      }
      if (op === 'quantile') {
        result.result = geometricQuantile(args.q!, p)
        result.note = 'quantile = smallest k with P(X <= k) >= q; failures-before-success convention'
        return result
      }
      if (!Number.isInteger(args.x)) {
        return { valid: false, error: `x must be an integer for a geometric distribution (got ${args.x})` }
      }
      if (args.x! < 0) return { valid: false, error: `x must be >= 0 (got ${args.x})` }
      if (op === 'pdf') result.result = geometricPmf(args.x!, p)
      else if (op === 'cdf') result.result = geometricCdf(args.x!, p)
      else result.result = geometricSurvival(args.x!, p)
      return result
    }
  }
}

/* ------------------------------------------------------------------ */
/* z_score                                                             */
/* ------------------------------------------------------------------ */

export type ZScoreMode = 'to_prob' | 'from_prob' | 'two_sided' | 'between'

export interface ZScoreResult {
  valid: boolean
  mode?: string
  z?: number
  z1?: number
  z2?: number
  probability?: number
  percentile?: number
  pValue?: number
  error?: string
}

export interface ZScoreArgs {
  mode: string
  z?: number
  p?: number
  z1?: number
  z2?: number
}

/** Standard-normal table math: z <-> probability conversions. */
export function zScore(args: ZScoreArgs): ZScoreResult {
  const mode = args.mode
  switch (mode) {
    case 'to_prob': {
      if (args.z === undefined || !Number.isFinite(args.z)) return { valid: false, error: `to_prob requires a finite z (got ${args.z})` }
      const prob = normalCdf(args.z, 0, 1)
      return { valid: true, mode, z: args.z, probability: prob, percentile: prob * 100 }
    }
    case 'from_prob': {
      if (!inRange(args.p, 0, 1) || args.p === 0 || args.p === 1) {
        return { valid: false, error: `from_prob requires p strictly in (0, 1) (got ${args.p})` }
      }
      return { valid: true, mode, z: normalQuantile(args.p, 0, 1), probability: args.p, percentile: args.p * 100 }
    }
    case 'two_sided': {
      if (args.z === undefined || !Number.isFinite(args.z)) return { valid: false, error: `two_sided requires a finite z (got ${args.z})` }
      const az = Math.abs(args.z)
      return { valid: true, mode, z: args.z, pValue: 2 * (1 - normalCdf(az, 0, 1)) }
    }
    case 'between': {
      if (args.z1 === undefined || !Number.isFinite(args.z1)) return { valid: false, error: `between requires a finite z1 (got ${args.z1})` }
      if (args.z2 === undefined || !Number.isFinite(args.z2)) return { valid: false, error: `between requires a finite z2 (got ${args.z2})` }
      const lo = Math.min(args.z1, args.z2)
      const hi = Math.max(args.z1, args.z2)
      return { valid: true, mode, z1: lo, z2: hi, probability: normalCdf(hi, 0, 1) - normalCdf(lo, 0, 1) }
    }
    default:
      return { valid: false, error: `unknown mode "${args.mode}" (expected to_prob, from_prob, two_sided or between)` }
  }
}

/* ------------------------------------------------------------------ */
/* confidence_interval                                                 */
/* ------------------------------------------------------------------ */

export type CiKind = 'mean_z' | 'mean_t' | 'proportion'

export interface ConfidenceResult {
  valid: boolean
  kind?: string
  lower?: number
  upper?: number
  marginOfError?: number
  criticalValue?: number
  standardError?: number
  center?: number
  n?: number
  conf?: number
  error?: string
}

export interface ConfidenceArgs {
  kind: string
  mean?: number
  sigma?: number
  sd?: number
  n?: number
  successes?: number
  conf?: number
}

/** Confidence interval construction: mean (z / t) or proportion (Wilson). */
export function confidenceInterval(args: ConfidenceArgs): ConfidenceResult {
  const kind = args.kind
  const conf = args.conf ?? 0.95
  if (!inRange(conf, 0, 1) || conf === 0 || conf === 1) {
    return { valid: false, error: `conf must lie strictly in (0, 1) (got ${args.conf})` }
  }
  const tail = (1 - conf) / 2

  if (kind === 'mean_z') {
    if (args.mean === undefined || !Number.isFinite(args.mean)) return { valid: false, error: `mean is required (got ${args.mean})` }
    if (args.sigma === undefined || !Number.isFinite(args.sigma) || args.sigma <= 0) {
      return { valid: false, error: `sigma must be a positive number (got ${args.sigma})` }
    }
    if (!isIntFinite(args.n, 1)) return { valid: false, error: `n must be an integer >= 1 (got ${args.n})` }
    const se = args.sigma / Math.sqrt(args.n)
    const z = normalQuantile(1 - tail, 0, 1)
    return {
      valid: true,
      kind,
      center: args.mean,
      lower: args.mean - z * se,
      upper: args.mean + z * se,
      marginOfError: z * se,
      criticalValue: z,
      standardError: se,
      n: args.n,
      conf,
    }
  }

  if (kind === 'mean_t') {
    if (args.mean === undefined || !Number.isFinite(args.mean)) return { valid: false, error: `mean is required (got ${args.mean})` }
    if (args.sd === undefined || !Number.isFinite(args.sd) || args.sd <= 0) {
      return { valid: false, error: `sd must be a positive number (got ${args.sd})` }
    }
    if (!isIntFinite(args.n, 2)) return { valid: false, error: `n must be an integer >= 2 (got ${args.n})` }
    const se = args.sd / Math.sqrt(args.n)
    const t = tQuantile(1 - tail, args.n - 1)
    return {
      valid: true,
      kind,
      center: args.mean,
      lower: args.mean - t * se,
      upper: args.mean + t * se,
      marginOfError: t * se,
      criticalValue: t,
      standardError: se,
      n: args.n,
      conf,
    }
  }

  if (kind === 'proportion') {
    if (!isIntFinite(args.n, 1)) return { valid: false, error: `n must be an integer >= 1 (got ${args.n})` }
    if (!isIntFinite(args.successes, 0) || args.successes > args.n) {
      return { valid: false, error: `successes must be an integer in [0, n] = [0, ${args.n}] (got ${args.successes})` }
    }
    const n = args.n
    const k = args.successes
    const z = normalQuantile(1 - tail, 0, 1)
    const phat = k / n
    const denom = 1 + (z * z) / n
    const center = (phat + (z * z) / (2 * n)) / denom
    const half = (z * Math.sqrt(phat * (1 - phat) / n + (z * z) / (4 * n * n))) / denom
    return {
      valid: true,
      kind,
      center,
      lower: center - half,
      upper: center + half,
      marginOfError: half,
      criticalValue: z,
      standardError: Math.sqrt(phat * (1 - phat) / n),
      n,
      conf,
    }
  }

  return { valid: false, error: `unknown kind "${args.kind}" (expected mean_z, mean_t or proportion)` }
}

/* ------------------------------------------------------------------ */
/* event_probability                                                   */
/* ------------------------------------------------------------------ */

export type EventOperation = 'union' | 'intersection' | 'conditional' | 'bayes' | 'complement' | 'at_least_one'

export interface EventResult {
  valid: boolean
  operation?: string
  result?: number
  formula?: string
  error?: string
}

export interface EventArgs {
  operation: string
  p?: number
  pA?: number
  pB?: number
  independent?: boolean
  pIntersection?: number
  pCondition?: number
  prior?: number
  truePositive?: number
  falsePositive?: number
  n?: number
}

/** Event probability identities: union / intersection / conditional / Bayes. */
export function eventProbability(args: EventArgs): EventResult {
  switch (args.operation) {
    case 'union': {
      if (!inRange(args.pA, 0, 1)) return { valid: false, error: `pA must lie in [0, 1] (got ${args.pA})` }
      if (!inRange(args.pB, 0, 1)) return { valid: false, error: `pB must lie in [0, 1] (got ${args.pB})` }
      const independent = args.independent ?? true
      if (independent) {
        return {
          valid: true,
          operation: args.operation,
          result: args.pA + args.pB - args.pA * args.pB,
          formula: 'P(A or B) = P(A) + P(B) - P(A)P(B) (independent events)',
        }
      }
      return {
        valid: true,
        operation: args.operation,
        result: args.pA + args.pB,
        formula: 'P(A or B) = P(A) + P(B) (treated as mutually exclusive when independent=false)',
      }
    }
    case 'intersection': {
      if (!inRange(args.pA, 0, 1)) return { valid: false, error: `pA must lie in [0, 1] (got ${args.pA})` }
      if (!inRange(args.pB, 0, 1)) return { valid: false, error: `pB must lie in [0, 1] (got ${args.pB})` }
      const independent = args.independent ?? true
      if (!independent) {
        return { valid: false, error: 'P(A and B) cannot be computed from marginal probabilities alone; use the conditional operation with P(A and B) given directly' }
      }
      return {
        valid: true,
        operation: args.operation,
        result: args.pA * args.pB,
        formula: 'P(A and B) = P(A)P(B) (independent events)',
      }
    }
    case 'conditional': {
      if (!inRange(args.pIntersection, 0, 1)) return { valid: false, error: `pIntersection must lie in [0, 1] (got ${args.pIntersection})` }
      if (!inRange(args.pCondition, 0, 1) || args.pCondition === 0) {
        return { valid: false, error: `pCondition must lie in (0, 1] (got ${args.pCondition})` }
      }
      if (args.pIntersection > args.pCondition) {
        return { valid: false, error: `pIntersection cannot exceed pCondition (got ${args.pIntersection} > ${args.pCondition})` }
      }
      return {
        valid: true,
        operation: args.operation,
        result: args.pIntersection / args.pCondition,
        formula: 'P(A|B) = P(A and B) / P(B)',
      }
    }
    case 'bayes': {
      if (!inRange(args.prior, 0, 1)) return { valid: false, error: `prior must lie in [0, 1] (got ${args.prior})` }
      if (!inRange(args.truePositive, 0, 1)) return { valid: false, error: `truePositive (P(E|H)) must lie in [0, 1] (got ${args.truePositive})` }
      if (!inRange(args.falsePositive, 0, 1)) return { valid: false, error: `falsePositive (P(E|not H)) must lie in [0, 1] (got ${args.falsePositive})` }
      const denom = args.prior * args.truePositive + (1 - args.prior) * args.falsePositive
      if (denom === 0) return { valid: false, error: 'P(E) evaluates to 0; posterior is undefined' }
      return {
        valid: true,
        operation: args.operation,
        result: (args.prior * args.truePositive) / denom,
        formula: 'P(H|E) = P(H)P(E|H) / [P(H)P(E|H) + P(not H)P(E|not H)]',
      }
    }
    case 'complement': {
      if (!inRange(args.p, 0, 1)) return { valid: false, error: `p must lie in [0, 1] (got ${args.p})` }
      return { valid: true, operation: args.operation, result: 1 - args.p, formula: 'P(not A) = 1 - P(A)' }
    }
    case 'at_least_one': {
      if (!inRange(args.p, 0, 1)) return { valid: false, error: `p must lie in [0, 1] (got ${args.p})` }
      if (!isIntFinite(args.n, 1)) return { valid: false, error: `n must be an integer >= 1 (got ${args.n})` }
      return {
        valid: true,
        operation: args.operation,
        result: 1 - Math.pow(1 - args.p, args.n),
        formula: 'P(at least one success in n trials) = 1 - (1 - p)^n',
      }
    }
    default:
      return { valid: false, error: `unknown operation "${args.operation}" (expected union, intersection, conditional, bayes, complement or at_least_one)` }
  }
}

/* ------------------------------------------------------------------ */
/* hypothesis_test                                                     */
/* ------------------------------------------------------------------ */

export type TestKind = 'mean_z' | 'mean_t' | 'proportion'
export type TestTail = 'two-sided' | 'left' | 'right'

const TAILS: readonly TestTail[] = ['two-sided', 'left', 'right']

export interface HypothesisResult {
  valid: boolean
  kind?: string
  tail?: string
  statistic?: number
  standardError?: number
  df?: number
  pValue?: number
  pValueTwoSided?: number
  pValueLeft?: number
  pValueRight?: number
  criticalValue?: number
  alpha?: number
  reject?: boolean
  note?: string
  error?: string
}

export interface HypothesisArgs {
  kind: string
  tail?: string
  alpha?: number
  sampleMean?: number
  mu0?: number
  sigma?: number
  sd?: number
  n?: number
  successes?: number
  p0?: number
}

function pValueForTail(tail: TestTail, two: number, left: number, right: number): number {
  if (tail === 'left') return left
  if (tail === 'right') return right
  return two
}

function criticalForTail(tail: TestTail, alpha: number, quantile: (p: number) => number): number {
  if (tail === 'left') return quantile(alpha)
  if (tail === 'right') return quantile(1 - alpha)
  return quantile(1 - alpha / 2)
}

/**
 * One-sample hypothesis tests: mean with known sigma (z), mean with unknown
 * sigma (Student-t, df = n - 1) and a single proportion (normal approximation).
 * Statistic, all three p-values, the tail-specific critical value and the
 * alpha decision are reported together so no step is left to recall.
 */
export function hypothesisTest(args: HypothesisArgs): HypothesisResult {
  const kind = args.kind
  const alpha = args.alpha ?? 0.05
  if (!inRange(alpha, 0, 1) || alpha === 0 || alpha === 1) {
    return { valid: false, error: `alpha must lie strictly in (0, 1) (got ${args.alpha})` }
  }
  const tail = (args.tail ?? 'two-sided') as TestTail
  if (!TAILS.includes(tail)) {
    return { valid: false, error: `unknown tail "${args.tail}" (expected two-sided, left or right)` }
  }

  /** Assemble the shared result: p-values from the null cdf, critical value per tail. */
  const finish = (
    statistic: number,
    standardError: number,
    df: number | undefined,
    quantile: (p: number) => number,
    note?: string,
  ): HypothesisResult => {
    const cdf = df === undefined ? (t: number) => normalCdf(t, 0, 1) : (t: number) => tCdf(t, df)
    const left = cdf(statistic)
    const right = 1 - left
    const two = 2 * (1 - cdf(Math.abs(statistic)))
    const pValue = pValueForTail(tail, two, left, right)
    const result: HypothesisResult = {
      valid: true,
      kind,
      tail,
      statistic,
      standardError,
      pValue,
      pValueTwoSided: two,
      pValueLeft: left,
      pValueRight: right,
      criticalValue: criticalForTail(tail, alpha, quantile),
      alpha,
      reject: pValue < alpha,
    }
    if (df !== undefined) result.df = df
    if (note !== undefined) result.note = note
    return result
  }

  if (kind === 'mean_z') {
    if (args.sampleMean === undefined || !Number.isFinite(args.sampleMean)) {
      return { valid: false, error: `sampleMean is required (got ${args.sampleMean})` }
    }
    if (args.mu0 === undefined || !Number.isFinite(args.mu0)) {
      return { valid: false, error: `mu0 (null-hypothesis mean) is required (got ${args.mu0})` }
    }
    if (args.sigma === undefined || !Number.isFinite(args.sigma) || args.sigma <= 0) {
      return { valid: false, error: `sigma (known population sd) must be positive (got ${args.sigma})` }
    }
    if (!isIntFinite(args.n, 1)) return { valid: false, error: `n must be an integer >= 1 (got ${args.n})` }
    const se = args.sigma / Math.sqrt(args.n)
    return finish((args.sampleMean - args.mu0) / se, se, undefined, (p) => normalQuantile(p, 0, 1))
  }

  if (kind === 'mean_t') {
    if (args.sampleMean === undefined || !Number.isFinite(args.sampleMean)) {
      return { valid: false, error: `sampleMean is required (got ${args.sampleMean})` }
    }
    if (args.mu0 === undefined || !Number.isFinite(args.mu0)) {
      return { valid: false, error: `mu0 (null-hypothesis mean) is required (got ${args.mu0})` }
    }
    if (args.sd === undefined || !Number.isFinite(args.sd) || args.sd <= 0) {
      return { valid: false, error: `sd (sample sd) must be positive (got ${args.sd})` }
    }
    if (!isIntFinite(args.n, 2)) return { valid: false, error: `n must be an integer >= 2 (got ${args.n})` }
    const df = args.n - 1
    const se = args.sd / Math.sqrt(args.n)
    return finish((args.sampleMean - args.mu0) / se, se, df, (p) => tQuantile(p, df))
  }

  if (kind === 'proportion') {
    if (!isIntFinite(args.n, 1)) return { valid: false, error: `n must be an integer >= 1 (got ${args.n})` }
    if (!isIntFinite(args.successes, 0) || args.successes > args.n) {
      return { valid: false, error: `successes must be an integer in [0, n] = [0, ${args.n}] (got ${args.successes})` }
    }
    if (!inRange(args.p0, 0, 1) || args.p0 === 0 || args.p0 === 1) {
      return { valid: false, error: `p0 (null-hypothesis proportion) must lie strictly in (0, 1) (got ${args.p0})` }
    }
    const n = args.n
    const p0 = args.p0
    const se = Math.sqrt((p0 * (1 - p0)) / n)
    const statistic = (args.successes / n - p0) / se
    const expected = Math.min(n * p0, n * (1 - p0))
    const note = expected < 5
      ? `normal approximation is shaky here: n*p0 = ${Number(expected.toPrecision(6))} (< 5); treat the p-value as indicative only`
      : undefined
    return finish(statistic, se, undefined, (p) => normalQuantile(p, 0, 1), note)
  }

  return { valid: false, error: `unknown kind "${args.kind}" (expected mean_z, mean_t or proportion)` }
}

/* ------------------------------------------------------------------ */
/* sample_size                                                         */
/* ------------------------------------------------------------------ */

export type SampleKind = 'mean_z' | 'proportion'
export type ProportionMethod = 'wald' | 'wilson'

/** Upper bound of the Wilson sample-size search (guards against runaway loops). */
const SAMPLE_SIZE_MAX_N = 1e7

export interface SampleSizeResult {
  valid: boolean
  kind?: string
  method?: string
  n?: number
  nExact?: number
  criticalValue?: number
  marginOfError?: number
  conf?: number
  assumedP?: number
  note?: string
  error?: string
}

export interface SampleSizeArgs {
  kind: string
  sigma?: number
  p?: number
  method?: string
  marginOfError?: number
  conf?: number
}

/**
 * Required sample size for a target margin of error: mean with known sigma
 * (closed form) and proportion (Wald closed form or the Wilson-consistent
 * smallest n, solved by binary search on the Wilson half-width).
 */
export function sampleSize(args: SampleSizeArgs): SampleSizeResult {
  const kind = args.kind
  const conf = args.conf ?? 0.95
  if (!inRange(conf, 0, 1) || conf === 0 || conf === 1) {
    return { valid: false, error: `conf must lie strictly in (0, 1) (got ${args.conf})` }
  }
  if (args.marginOfError === undefined || !Number.isFinite(args.marginOfError) || args.marginOfError <= 0) {
    return { valid: false, error: `marginOfError must be a positive number (got ${args.marginOfError})` }
  }
  const e = args.marginOfError
  const z = normalQuantile(1 - (1 - conf) / 2, 0, 1)

  if (kind === 'mean_z') {
    if (args.sigma === undefined || !Number.isFinite(args.sigma) || args.sigma <= 0) {
      return { valid: false, error: `sigma (known population sd) must be positive (got ${args.sigma})` }
    }
    const nExact = ((z * args.sigma) / e) ** 2
    return { valid: true, kind, criticalValue: z, marginOfError: e, conf, nExact, n: Math.ceil(nExact) }
  }

  if (kind === 'proportion') {
    const method = (args.method ?? 'wald') as ProportionMethod
    if (method !== 'wald' && method !== 'wilson') {
      return { valid: false, error: `unknown method "${args.method}" (expected wald or wilson)` }
    }
    const p = args.p ?? 0.5
    if (!Number.isFinite(p) || p <= 0 || p >= 1) {
      return { valid: false, error: `p (expected proportion) must lie strictly in (0, 1) (got ${args.p})` }
    }
    const assumed = args.p === undefined
      ? 'p defaults to 0.5 (the conservative worst case: p(1-p) is maximal)'
      : undefined

    if (method === 'wald') {
      const nExact = (z * z * p * (1 - p)) / (e * e)
      const result: SampleSizeResult = {
        valid: true,
        kind,
        method,
        criticalValue: z,
        marginOfError: e,
        conf,
        assumedP: p,
        nExact,
        n: Math.ceil(nExact),
      }
      result.note = assumed ?? 'Wald closed form n = z^2 p(1-p) / E^2'
      return result
    }

    // Wilson: half-width is strictly decreasing in n for fixed p and conf,
    // so the smallest n meeting the target is found by binary search.
    const halfWidth = (n: number): number => {
      const w = (z * Math.sqrt((p * (1 - p)) / n + (z * z) / (4 * n * n))) / (1 + (z * z) / n)
      return w
    }
    if (halfWidth(SAMPLE_SIZE_MAX_N) > e) {
      return { valid: false, error: `no sample size up to ${SAMPLE_SIZE_MAX_N} reaches margin of error ${e}; loosen marginOfError` }
    }
    let lo = 1
    let hi = SAMPLE_SIZE_MAX_N
    while (lo < hi) {
      const mid = Math.floor((lo + hi) / 2)
      if (halfWidth(mid) <= e) hi = mid
      else lo = mid + 1
    }
    const result: SampleSizeResult = {
      valid: true,
      kind,
      method,
      criticalValue: z,
      marginOfError: e,
      conf,
      assumedP: p,
      n: lo,
    }
    result.note = `Wilson target: smallest n whose Wilson half-width (${fmtNumber(halfWidth(lo))}) is <= ${fmtNumber(e)}${assumed === undefined ? '' : `; ${assumed}`}`
    return result
  }

  return { valid: false, error: `unknown kind "${args.kind}" (expected mean_z or proportion)` }
}

/* ------------------------------------------------------------------ */
/* two_sample_test                                                     */
/* ------------------------------------------------------------------ */

export type TwoSampleKind = 'mean_z' | 'mean_welch' | 'mean_pooled' | 'proportion'

const TWO_SAMPLE_KINDS: readonly TwoSampleKind[] = ['mean_z', 'mean_welch', 'mean_pooled', 'proportion']

export interface TwoSampleResult {
  valid: boolean
  kind?: string
  tail?: string
  estimate1?: number
  estimate2?: number
  difference?: number
  delta0?: number
  standardError?: number
  statistic?: number
  df?: number
  pValue?: number
  pValueTwoSided?: number
  pValueLeft?: number
  pValueRight?: number
  criticalValue?: number
  alpha?: number
  pooledProportion?: number
  pooledVariance?: number
  reject?: boolean
  note?: string
  error?: string
}

export interface TwoSampleArgs {
  kind: string
  tail?: string
  alpha?: number
  delta0?: number
  mean1?: number
  mean2?: number
  sigma1?: number
  sigma2?: number
  sd1?: number
  sd2?: number
  n1?: number
  n2?: number
  successes1?: number
  successes2?: number
}

/** Positive-variance guard shared by the two-sample mean kinds. */
function positiveSd(value: number | undefined, label: string): string | undefined {
  if (value === undefined || !Number.isFinite(value) || value <= 0) {
    return `${label} must be a positive number (got ${value})`
  }
  return undefined
}

/**
 * Two-sample hypothesis tests: difference of means with known sigmas (z),
 * with unknown sigmas under Welch (unequal variances) or pooled (equal
 * variances) assumptions, and a difference of two proportions (pooled normal
 * approximation). Reports both group estimates, the difference, the standard
 * error, the statistic, the Welch–Satterthwaite / pooled df, all three
 * p-values, the tail-specific critical value and the alpha decision.
 */
export function twoSampleTest(args: TwoSampleArgs): TwoSampleResult {
  const kind = args.kind as TwoSampleKind
  if (!TWO_SAMPLE_KINDS.includes(kind)) {
    return {
      valid: false,
      error: `unknown kind "${args.kind}" (expected mean_z, mean_welch, mean_pooled or proportion)`,
    }
  }
  const alpha = args.alpha ?? 0.05
  if (!Number.isFinite(alpha) || alpha <= 0 || alpha >= 1) {
    return { valid: false, error: `alpha must lie strictly in (0, 1) (got ${args.alpha})` }
  }
  const tail = (args.tail ?? 'two-sided') as TestTail
  if (!TAILS.includes(tail)) {
    return { valid: false, error: `unknown tail "${args.tail}" (expected two-sided, left or right)` }
  }
  const delta0 = args.delta0 ?? 0
  if (!Number.isFinite(delta0)) {
    return { valid: false, error: `delta0 (null-hypothesis difference) must be a finite number (got ${args.delta0})` }
  }

  /** Shared tail/decision assembly (same convention as hypothesis_test). */
  const finish = (
    estimate1: number,
    estimate2: number,
    difference: number,
    standardError: number,
    df: number | undefined,
    quantile: (p: number) => number,
    extra: { pooledProportion?: number; pooledVariance?: number },
    note?: string,
  ): TwoSampleResult => {
    if (!(standardError > 0)) {
      return {
        valid: false,
        error: 'the standard error is zero, so the test statistic is undefined — check that both groups have positive spread and n >= 1',
      }
    }
    const statistic = (difference - delta0) / standardError
    const cdf = df === undefined ? (t: number) => normalCdf(t, 0, 1) : (t: number) => tCdf(t, df)
    const left = cdf(statistic)
    if (!Number.isFinite(left)) {
      return { valid: false, error: 'the tail probability is not a finite number — the inputs are outside the numeric range of this implementation' }
    }
    const right = 1 - left
    const two = Math.min(1, 2 * (1 - cdf(Math.abs(statistic))))
    const pValue = pValueForTail(tail, two, left, right)
    const result: TwoSampleResult = {
      valid: true,
      kind,
      tail,
      estimate1,
      estimate2,
      difference,
      delta0,
      standardError,
      statistic,
      pValue,
      pValueTwoSided: two,
      pValueLeft: left,
      pValueRight: right,
      criticalValue: criticalForTail(tail, alpha, quantile),
      alpha,
      reject: pValue < alpha,
    }
    if (df !== undefined) result.df = df
    if (extra.pooledProportion !== undefined) result.pooledProportion = extra.pooledProportion
    if (extra.pooledVariance !== undefined) result.pooledVariance = extra.pooledVariance
    if (note !== undefined) result.note = note
    return result
  }

  const needMean = (label: string, value: number | undefined): string | undefined => {
    if (value === undefined || !Number.isFinite(value)) {
      return `${label} is required and must be a finite number (got ${value})`
    }
    return undefined
  }

  if (kind === 'mean_z' || kind === 'mean_welch' || kind === 'mean_pooled') {
    const meanError = needMean('mean1', args.mean1) ?? needMean('mean2', args.mean2)
    if (meanError !== undefined) return { valid: false, error: meanError }
    const n1 = args.n1
    const n2 = args.n2
    if (!isIntFinite(n1, 1)) return { valid: false, error: `n1 must be an integer >= 1 (got ${args.n1})` }
    if (!isIntFinite(n2, 1)) return { valid: false, error: `n2 must be an integer >= 1 (got ${args.n2})` }
    const difference = args.mean1! - args.mean2!

    if (kind === 'mean_z') {
      const sdError = positiveSd(args.sigma1, 'sigma1') ?? positiveSd(args.sigma2, 'sigma2')
      if (sdError !== undefined) return { valid: false, error: sdError }
      const se = Math.sqrt((args.sigma1! ** 2) / n1 + (args.sigma2! ** 2) / n2)
      return finish(args.mean1!, args.mean2!, difference, se, undefined, (p) => normalQuantile(p, 0, 1), {})
    }

    if (n1 < 2) return { valid: false, error: `n1 must be an integer >= 2 for a sample-variance test (got ${args.n1})` }
    if (n2 < 2) return { valid: false, error: `n2 must be an integer >= 2 for a sample-variance test (got ${args.n2})` }
    const sdError = positiveSd(args.sd1, 'sd1') ?? positiveSd(args.sd2, 'sd2')
    if (sdError !== undefined) return { valid: false, error: sdError }
    const sd1 = args.sd1!
    const sd2 = args.sd2!

    if (kind === 'mean_welch') {
      const v1 = (sd1 * sd1) / n1
      const v2 = (sd2 * sd2) / n2
      const se = Math.sqrt(v1 + v2)
      if (!(se > 0)) return finish(args.mean1!, args.mean2!, difference, se, undefined, (p) => normalQuantile(p, 0, 1), {})
      const df = ((v1 + v2) ** 2) / ((v1 * v1) / (n1 - 1) + (v2 * v2) / (n2 - 1))
      const note = `Welch–Satterthwaite df ${fmtNumber(df)} is fractional and is not rounded — the t tail is evaluated at that exact df`
      return finish(args.mean1!, args.mean2!, difference, se, df, (p) => tQuantile(p, df), {}, note)
    }

    const df = n1 + n2 - 2
    const pooledVariance = ((n1 - 1) * sd1 * sd1 + (n2 - 1) * sd2 * sd2) / df
    const se = Math.sqrt(pooledVariance * (1 / n1 + 1 / n2))
    return finish(args.mean1!, args.mean2!, difference, se, df, (p) => tQuantile(p, df), { pooledVariance })
  }

  // proportion: two independent proportions, pooled (null) standard error.
  const n1 = args.n1
  const n2 = args.n2
  if (!isIntFinite(n1, 1)) return { valid: false, error: `n1 must be an integer >= 1 (got ${args.n1})` }
  if (!isIntFinite(n2, 1)) return { valid: false, error: `n2 must be an integer >= 1 (got ${args.n2})` }
  if (!isIntFinite(args.successes1, 0) || args.successes1 > n1) {
    return { valid: false, error: `successes1 must be an integer in [0, n1] = [0, ${n1}] (got ${args.successes1})` }
  }
  if (!isIntFinite(args.successes2, 0) || args.successes2 > n2) {
    return { valid: false, error: `successes2 must be an integer in [0, n2] = [0, ${n2}] (got ${args.successes2})` }
  }
  const p1 = args.successes1 / n1
  const p2 = args.successes2 / n2
  const pooled = (args.successes1 + args.successes2) / (n1 + n2)
  if (pooled === 0 || pooled === 1) {
    return {
      valid: false,
      error: `the pooled proportion is ${pooled}, so the pooled standard error is zero and the test is undefined — both groups have identical all-fail or all-success outcomes`,
    }
  }
  const se = Math.sqrt(pooled * (1 - pooled) * (1 / n1 + 1 / n2))
  const smallestCell = Math.min(n1 * pooled, n1 * (1 - pooled), n2 * pooled, n2 * (1 - pooled))
  const note = smallestCell < 5
    ? `normal approximation is shaky here: the smallest expected cell count is ${fmtNumber(smallestCell)} (< 5); treat the p-value as indicative only`
    : undefined
  return finish(p1, p2, p1 - p2, se, undefined, (p) => normalQuantile(p, 0, 1), { pooledProportion: pooled }, note)
}

/* ------------------------------------------------------------------ */
/* Variance ratio (F test) — "should I have used Welch?"               */
/* ------------------------------------------------------------------ */

export type VarianceTail = 'two-sided' | 'left' | 'right'

export interface VarianceRatioResult {
  valid: boolean
  ratio?: number
  n1?: number
  n2?: number
  df1?: number
  df2?: number
  tail?: string
  pValue?: number
  pValueTwoSided?: number
  pValueLeft?: number
  pValueRight?: number
  criticalValue?: number
  criticalValueLower?: number
  criticalValueUpper?: number
  alpha?: number
  reject?: boolean
  guidance?: 'welch' | 'pooled'
  note?: string
  error?: string
}

export interface VarianceRatioArgs {
  sd1?: number
  sd2?: number
  n1?: number
  n2?: number
  alpha?: number
  tail?: VarianceTail
}

/**
 * F test on the ratio of two sample variances: does group 1 spread more than
 * group 2? Reports the variance ratio, both dfs, all three p-values, the
 * tail-specific critical value plus the two-sided bounds, and a guidance field
 * that says which two-sample t route the data argues for.
 */
export function varianceRatio(args: VarianceRatioArgs): VarianceRatioResult {
  const alpha = args.alpha ?? 0.05
  if (!Number.isFinite(alpha) || alpha <= 0 || alpha >= 1) {
    return { valid: false, error: `alpha must lie strictly in (0, 1) (got ${args.alpha})` }
  }
  const tail = (args.tail ?? 'two-sided') as VarianceTail
  if (!TAILS.includes(tail as TestTail)) {
    return { valid: false, error: `unknown tail "${args.tail}" (expected two-sided, left or right)` }
  }
  const sdError = positiveSd(args.sd1, 'sd1') ?? positiveSd(args.sd2, 'sd2')
  if (sdError !== undefined) return { valid: false, error: sdError }
  const n1 = args.n1
  const n2 = args.n2
  if (!isIntFinite(n1, 2)) {
    return { valid: false, error: `n1 must be an integer >= 2 for a sample-variance test (got ${args.n1})` }
  }
  if (!isIntFinite(n2, 2)) {
    return { valid: false, error: `n2 must be an integer >= 2 for a sample-variance test (got ${args.n2})` }
  }

  const sd1 = args.sd1!
  const sd2 = args.sd2!
  const ratio = (sd1 * sd1) / (sd2 * sd2)
  const df1 = n1 - 1
  const df2 = n2 - 1
  const left = fCdf(ratio, df1, df2)
  if (!Number.isFinite(left)) {
    return { valid: false, error: 'the tail probability is not a finite number — the inputs are outside the numeric range of this implementation' }
  }
  const right = 1 - left
  const two = Math.min(1, 2 * Math.min(left, right))
  const pValue = tail === 'two-sided' ? two : tail === 'left' ? left : right
  const halves = tail === 'two-sided' ? 2 : 1
  const criticalValueUpper = fQuantile(1 - alpha / halves, df1, df2)
  const criticalValueLower = fQuantile(alpha / halves, df1, df2)
  const reject = pValue < alpha
  const note = reject
    ? 'the variances differ beyond what sampling noise explains at this alpha — use the Welch two-sample test (mean_welch) rather than the pooled one'
    : 'failing to reject is not evidence that the variances are equal: the F test assumes both samples are normal and has low power at small n, so a non-significant result is weaker evidence than it looks — Welch (mean_welch) is still the safe default'
  return {
    valid: true,
    ratio,
    n1,
    n2,
    df1,
    df2,
    tail,
    pValue,
    pValueTwoSided: two,
    pValueLeft: left,
    pValueRight: right,
    criticalValue: tail === 'left' ? criticalValueLower : criticalValueUpper,
    criticalValueLower,
    criticalValueUpper,
    alpha,
    reject,
    guidance: reject ? 'welch' : 'pooled',
    note,
  }
}

/* ------------------------------------------------------------------ */
/* Effect size — Cohen's d, its interval, CLES and TOST equivalence     */
/* ------------------------------------------------------------------ */

export interface EffectSizeResult {
  valid: boolean
  mean1?: number
  mean2?: number
  difference?: number
  pooledSd?: number
  df?: number
  cohensD?: number
  hedgesG?: number
  correction?: number
  conf?: number
  standardError?: number
  criticalValue?: number
  intervalMethod?: string
  lower?: number
  upper?: number
  hedgesGLower?: number
  hedgesGUpper?: number
  normalLower?: number
  normalUpper?: number
  commonLanguageEffectSize?: number
  magnitude?: string
  equivalenceMargin?: number
  tostLower?: number
  tostUpper?: number
  tostP?: number
  equivalent?: boolean
  nonInferiorityMargin?: number
  nonInferiorityP?: number
  nonInferior?: boolean
  alpha?: number
  note?: string
  error?: string
}

export interface EffectSizeArgs {
  mean1?: number
  mean2?: number
  sd1?: number
  sd2?: number
  n1?: number
  n2?: number
  conf?: number
  equivalenceMargin?: number
  nonInferiorityMargin?: number
  intervalMethod?: string
  alpha?: number
}

/** Cohen's conventional labels — conventions from his 1988 book, not laws. */
function magnitudeLabel(d: number): string {
  const a = Math.abs(d)
  if (a < 0.2) return 'negligible'
  if (a < 0.5) return 'small'
  if (a < 0.8) return 'medium'
  return 'large'
}

/**
 * Standardised mean difference (Cohen's d) with Hedges' small-sample
 * correction, a large-sample confidence interval, the common-language effect
 * size (probability that a random draw from group 1 exceeds one from group 2)
 * and — when a margin is given — a TOST equivalence test on the raw mean
 * difference.
 */
export function effectSize(args: EffectSizeArgs): EffectSizeResult {
  const meanError = (label: string, value: number | undefined): string | undefined =>
    value === undefined || !Number.isFinite(value) ? `${label} is required and must be a finite number (got ${value})` : undefined
  const bad = meanError('mean1', args.mean1) ?? meanError('mean2', args.mean2)
  if (bad !== undefined) return { valid: false, error: bad }
  const sdError = positiveSd(args.sd1, 'sd1') ?? positiveSd(args.sd2, 'sd2')
  if (sdError !== undefined) return { valid: false, error: sdError }
  const n1 = args.n1
  const n2 = args.n2
  if (!isIntFinite(n1, 2)) {
    return { valid: false, error: `n1 must be an integer >= 2 (got ${args.n1})` }
  }
  if (!isIntFinite(n2, 2)) {
    return { valid: false, error: `n2 must be an integer >= 2 (got ${args.n2})` }
  }
  const conf = args.conf ?? 0.95
  if (!Number.isFinite(conf) || conf <= 0 || conf >= 1) {
    return { valid: false, error: `conf must lie strictly in (0, 1) (got ${args.conf})` }
  }
  const alpha = args.alpha ?? 0.05
  if (!Number.isFinite(alpha) || alpha <= 0 || alpha >= 1) {
    return { valid: false, error: `alpha must lie strictly in (0, 1) (got ${args.alpha})` }
  }
  const margin = args.equivalenceMargin
  if (margin !== undefined && (!Number.isFinite(margin) || margin <= 0)) {
    return { valid: false, error: `equivalenceMargin must be a finite number > 0 (got ${args.equivalenceMargin})` }
  }
  const niMargin = args.nonInferiorityMargin
  if (niMargin !== undefined && (!Number.isFinite(niMargin) || niMargin <= 0)) {
    return { valid: false, error: `nonInferiorityMargin must be a finite number > 0 (got ${args.nonInferiorityMargin})` }
  }
  const method = args.intervalMethod ?? 'exact'
  if (method !== 'exact' && method !== 'normal') {
    return { valid: false, error: `intervalMethod must be "exact" or "normal" (got ${args.intervalMethod})` }
  }

  const sd1 = args.sd1!
  const sd2 = args.sd2!
  const df = n1 + n2 - 2
  const pooledVariance = ((n1 - 1) * sd1 * sd1 + (n2 - 1) * sd2 * sd2) / df
  const pooledSd = Math.sqrt(pooledVariance)
  const difference = args.mean1! - args.mean2!
  const d = difference / pooledSd
  const correction = 1 - 3 / (4 * df - 1)
  const standardError = Math.sqrt((n1 + n2) / (n1 * n2) + (d * d) / (2 * (n1 + n2)))
  const criticalValue = normalQuantile((1 + conf) / 2, 0, 1)
  const normalLower = d - criticalValue * standardError
  const normalUpper = d + criticalValue * standardError
  const nEff = (n1 * n2) / (n1 + n2)
  const exact = method === 'exact' ? exactDInterval(d, df, nEff, conf) : undefined
  const lower = exact === undefined ? normalLower : exact.lower
  const upper = exact === undefined ? normalUpper : exact.upper
  const intervalMethod = exact === undefined ? 'normal-approximation' : 'noncentral-t'
  const notes: string[] = []
  if (exact === undefined) {
    notes.push(method === 'normal'
      ? 'the interval is the large-sample normal approximation (intervalMethod "normal"): it understates the uncertainty of d at small n'
      : `the noncentral-t interval could not be bracketed at df = ${df} for this d, so the large-sample normal approximation is reported instead — at this sample size it is optimistic`)
  } else if (exact.approximate) {
    notes.push('the interval is inverted from the noncentral t CDF, but this interval needs a noncentrality past the series\' reach (|ncp| > 37.6), so its far tail used the A&S normal approximation — treat the bounds as approximate to a few 1e-4 in d')
  } else {
    notes.push('the interval is the exact noncentral-t inversion of Steiger & Fouladi, solved numerically at this df; the normal-approximation interval is reported alongside so the small-sample cost of the shortcut stays visible')
  }
  const result: EffectSizeResult = {
    valid: true,
    mean1: args.mean1!,
    mean2: args.mean2!,
    difference,
    pooledSd,
    df,
    cohensD: d,
    hedgesG: d * correction,
    correction,
    conf,
    standardError,
    criticalValue,
    intervalMethod,
    lower,
    upper,
    hedgesGLower: lower * correction,
    hedgesGUpper: upper * correction,
    normalLower,
    normalUpper,
    commonLanguageEffectSize: normalCdf(d / Math.SQRT2, 0, 1),
    magnitude: magnitudeLabel(d),
  }

  if (margin !== undefined) {
    const seDiff = pooledSd * Math.sqrt(1 / n1 + 1 / n2)
    if (!(seDiff > 0)) {
      return { valid: false, error: 'the standard error of the difference is zero, so the equivalence test is undefined' }
    }
    const pLower = 1 - tCdf((difference + margin) / seDiff, df)
    const pUpper = tCdf((difference - margin) / seDiff, df)
    const tostP = Math.max(pLower, pUpper)
    result.equivalenceMargin = margin
    result.tostLower = pLower
    result.tostUpper = pUpper
    result.tostP = tostP
    result.equivalent = tostP < alpha
    result.alpha = alpha
    notes.push(result.equivalent
      ? `the mean difference lies within +/-${fmtNumber(margin)} at alpha = ${fmtNumber(alpha)} — equivalence is established only for this margin on the raw difference, not for d`
      : `equivalence is not established at alpha = ${fmtNumber(alpha)} for a margin of ${fmtNumber(margin)}: the larger of the two one-sided p-values is ${fmtNumber(tostP)}, so the data are compatible with a difference outside the margin`)
  }

  if (niMargin !== undefined) {
    const seDiff = pooledSd * Math.sqrt(1 / n1 + 1 / n2)
    const pValue = 1 - tCdf((difference + niMargin) / seDiff, df)
    result.nonInferiorityMargin = niMargin
    result.nonInferiorityP = pValue
    result.nonInferior = pValue < alpha
    result.alpha = alpha
    notes.push(result.nonInferior
      ? `non-inferiority is established at alpha = ${fmtNumber(alpha)} for a margin of ${fmtNumber(niMargin)}: the difference is significantly above -${fmtNumber(niMargin)} (one-sided p = ${fmtNumber(pValue)}) — this claims only "not worse by more than the margin", never superiority`
      : `non-inferiority is not established at alpha = ${fmtNumber(alpha)} for a margin of ${fmtNumber(niMargin)}: the one-sided p-value is ${fmtNumber(pValue)}, so a shortfall as large as the margin is still compatible with the data`)
  }

  result.note = notes.join('; ')
  return result
}

interface ExactInterval {
  lower: number
  upper: number
  approximate: boolean
}

/**
 * Solve P(T <= tObs | df, ncp) = target for ncp by bisection. The noncentral t
 * CDF is strictly decreasing in ncp, so the bracket [lo, hi] with
 * F(lo) > target > F(hi) holds exactly one root.
 */
function solveNoncentrality(tObs: number, df: number, target: number): number | undefined {
  let lo = -200
  let hi = 200
  if (!(noncentralTCdf(tObs, df, lo) >= target)) return undefined
  if (!(noncentralTCdf(tObs, df, hi) <= target)) return undefined
  for (let i = 0; i < 120; i++) {
    const mid = 0.5 * (lo + hi)
    if (noncentralTCdf(tObs, df, mid) > target) {
      lo = mid
    } else {
      hi = mid
    }
  }
  return 0.5 * (lo + hi)
}

/**
 * Exact (Steiger & Fouladi) confidence interval for Cohen's d: with
 * t_obs = d*sqrt(n1*n2/(n1+n2)) ~ t'(df, d*sqrt(n1*n2/(n1+n2))), the bounds are
 * the noncentralities whose CDF at t_obs is alpha/2 and 1 - alpha/2, mapped
 * back to the d scale. Assumes the pooled-sd normal-theory model — the same
 * assumption the point estimate already makes.
 */
function exactDInterval(d: number, df: number, nEff: number, conf: number): ExactInterval | undefined {
  if (!(nEff > 0)) return undefined
  const root = Math.sqrt(nEff)
  const tObs = d * root
  const alphaHalf = (1 - conf) / 2
  const deltaLower = solveNoncentrality(tObs, df, 1 - alphaHalf)
  const deltaUpper = solveNoncentrality(tObs, df, alphaHalf)
  if (deltaLower === undefined || deltaUpper === undefined) return undefined
  const approximate = noncentralTIsApproximate(deltaLower) || noncentralTIsApproximate(deltaUpper)
  return { lower: deltaLower / root, upper: deltaUpper / root, approximate }
}

/** Compact numeric rendering for note strings (never exponent-soup). */
function fmtNumber(value: number): string {
  return String(Number(value.toPrecision(8)))
}
