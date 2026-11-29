/**
 * dsh-probstat/core — engine functions behind the four tools.
 *
 * Each engine validates its inputs, computes with the math primitives and
 * assembles a result object. Discipline: only assign keys that hold values
 * (lossless-JSON gate), never `{ key: undefined }`.
 *
 * @module dsh-probstat/core
 */
export type DistKind = 'normal' | 'binomial' | 'poisson' | 'exponential' | 'uniform' | 'geometric';
export type DistOperation = 'pdf' | 'cdf' | 'survival' | 'quantile' | 'stats';
export interface DistCalcResult {
    valid: boolean;
    distribution?: string;
    operation?: string;
    result?: number;
    mean?: number;
    variance?: number;
    sd?: number;
    note?: string;
    error?: string;
}
export interface DistCalcArgs {
    distribution: string;
    operation?: string;
    x?: number;
    q?: number;
    n?: number;
    p?: number;
    lambda?: number;
    mean?: number;
    sd?: number;
    a?: number;
    b?: number;
}
/** Distribution calculator: pdf / cdf / survival / quantile / stats. */
export declare function distCalc(args: DistCalcArgs): DistCalcResult;
export type ZScoreMode = 'to_prob' | 'from_prob' | 'two_sided' | 'between';
export interface ZScoreResult {
    valid: boolean;
    mode?: string;
    z?: number;
    z1?: number;
    z2?: number;
    probability?: number;
    percentile?: number;
    pValue?: number;
    error?: string;
}
export interface ZScoreArgs {
    mode: string;
    z?: number;
    p?: number;
    z1?: number;
    z2?: number;
}
/** Standard-normal table math: z <-> probability conversions. */
export declare function zScore(args: ZScoreArgs): ZScoreResult;
export type CiKind = 'mean_z' | 'mean_t' | 'proportion';
export interface ConfidenceResult {
    valid: boolean;
    kind?: string;
    lower?: number;
    upper?: number;
    marginOfError?: number;
    criticalValue?: number;
    standardError?: number;
    center?: number;
    n?: number;
    conf?: number;
    error?: string;
}
export interface ConfidenceArgs {
    kind: string;
    mean?: number;
    sigma?: number;
    sd?: number;
    n?: number;
    successes?: number;
    conf?: number;
}
/** Confidence interval construction: mean (z / t) or proportion (Wilson). */
export declare function confidenceInterval(args: ConfidenceArgs): ConfidenceResult;
export type EventOperation = 'union' | 'intersection' | 'conditional' | 'bayes' | 'complement' | 'at_least_one';
export interface EventResult {
    valid: boolean;
    operation?: string;
    result?: number;
    formula?: string;
    error?: string;
}
export interface EventArgs {
    operation: string;
    p?: number;
    pA?: number;
    pB?: number;
    independent?: boolean;
    pIntersection?: number;
    pCondition?: number;
    prior?: number;
    truePositive?: number;
    falsePositive?: number;
    n?: number;
}
/** Event probability identities: union / intersection / conditional / Bayes. */
export declare function eventProbability(args: EventArgs): EventResult;
export type TestKind = 'mean_z' | 'mean_t' | 'proportion';
export type TestTail = 'two-sided' | 'left' | 'right';
export interface HypothesisResult {
    valid: boolean;
    kind?: string;
    tail?: string;
    statistic?: number;
    standardError?: number;
    df?: number;
    pValue?: number;
    pValueTwoSided?: number;
    pValueLeft?: number;
    pValueRight?: number;
    criticalValue?: number;
    alpha?: number;
    reject?: boolean;
    note?: string;
    error?: string;
}
export interface HypothesisArgs {
    kind: string;
    tail?: string;
    alpha?: number;
    sampleMean?: number;
    mu0?: number;
    sigma?: number;
    sd?: number;
    n?: number;
    successes?: number;
    p0?: number;
}
/**
 * One-sample hypothesis tests: mean with known sigma (z), mean with unknown
 * sigma (Student-t, df = n - 1) and a single proportion (normal approximation).
 * Statistic, all three p-values, the tail-specific critical value and the
 * alpha decision are reported together so no step is left to recall.
 */
export declare function hypothesisTest(args: HypothesisArgs): HypothesisResult;
export type SampleKind = 'mean_z' | 'proportion';
export type ProportionMethod = 'wald' | 'wilson';
export interface SampleSizeResult {
    valid: boolean;
    kind?: string;
    method?: string;
    n?: number;
    nExact?: number;
    criticalValue?: number;
    marginOfError?: number;
    conf?: number;
    assumedP?: number;
    note?: string;
    error?: string;
}
export interface SampleSizeArgs {
    kind: string;
    sigma?: number;
    p?: number;
    method?: string;
    marginOfError?: number;
    conf?: number;
}
/**
 * Required sample size for a target margin of error: mean with known sigma
 * (closed form) and proportion (Wald closed form or the Wilson-consistent
 * smallest n, solved by binary search on the Wilson half-width).
 */
export declare function sampleSize(args: SampleSizeArgs): SampleSizeResult;
export type TwoSampleKind = 'mean_z' | 'mean_welch' | 'mean_pooled' | 'proportion';
export interface TwoSampleResult {
    valid: boolean;
    kind?: string;
    tail?: string;
    estimate1?: number;
    estimate2?: number;
    difference?: number;
    delta0?: number;
    standardError?: number;
    statistic?: number;
    df?: number;
    pValue?: number;
    pValueTwoSided?: number;
    pValueLeft?: number;
    pValueRight?: number;
    criticalValue?: number;
    alpha?: number;
    pooledProportion?: number;
    pooledVariance?: number;
    reject?: boolean;
    note?: string;
    error?: string;
}
export interface TwoSampleArgs {
    kind: string;
    tail?: string;
    alpha?: number;
    delta0?: number;
    mean1?: number;
    mean2?: number;
    sigma1?: number;
    sigma2?: number;
    sd1?: number;
    sd2?: number;
    n1?: number;
    n2?: number;
    successes1?: number;
    successes2?: number;
}
/**
 * Two-sample hypothesis tests: difference of means with known sigmas (z),
 * with unknown sigmas under Welch (unequal variances) or pooled (equal
 * variances) assumptions, and a difference of two proportions (pooled normal
 * approximation). Reports both group estimates, the difference, the standard
 * error, the statistic, the Welch–Satterthwaite / pooled df, all three
 * p-values, the tail-specific critical value and the alpha decision.
 */
export declare function twoSampleTest(args: TwoSampleArgs): TwoSampleResult;
export type VarianceTail = 'two-sided' | 'left' | 'right';
export interface VarianceRatioResult {
    valid: boolean;
    ratio?: number;
    n1?: number;
    n2?: number;
    df1?: number;
    df2?: number;
    tail?: string;
    pValue?: number;
    pValueTwoSided?: number;
    pValueLeft?: number;
    pValueRight?: number;
    criticalValue?: number;
    criticalValueLower?: number;
    criticalValueUpper?: number;
    alpha?: number;
    reject?: boolean;
    guidance?: 'welch' | 'pooled';
    note?: string;
    error?: string;
}
export interface VarianceRatioArgs {
    sd1?: number;
    sd2?: number;
    n1?: number;
    n2?: number;
    alpha?: number;
    tail?: VarianceTail;
}
/**
 * F test on the ratio of two sample variances: does group 1 spread more than
 * group 2? Reports the variance ratio, both dfs, all three p-values, the
 * tail-specific critical value plus the two-sided bounds, and a guidance field
 * that says which two-sample t route the data argues for.
 */
export declare function varianceRatio(args: VarianceRatioArgs): VarianceRatioResult;
export interface EffectSizeResult {
    valid: boolean;
    mean1?: number;
    mean2?: number;
    difference?: number;
    pooledSd?: number;
    df?: number;
    cohensD?: number;
    hedgesG?: number;
    correction?: number;
    conf?: number;
    standardError?: number;
    criticalValue?: number;
    intervalMethod?: string;
    lower?: number;
    upper?: number;
    hedgesGLower?: number;
    hedgesGUpper?: number;
    normalLower?: number;
    normalUpper?: number;
    commonLanguageEffectSize?: number;
    magnitude?: string;
    equivalenceMargin?: number;
    tostLower?: number;
    tostUpper?: number;
    tostP?: number;
    equivalent?: boolean;
    nonInferiorityMargin?: number;
    nonInferiorityP?: number;
    nonInferior?: boolean;
    alpha?: number;
    note?: string;
    error?: string;
}
export interface EffectSizeArgs {
    mean1?: number;
    mean2?: number;
    sd1?: number;
    sd2?: number;
    n1?: number;
    n2?: number;
    conf?: number;
    equivalenceMargin?: number;
    nonInferiorityMargin?: number;
    intervalMethod?: string;
    alpha?: number;
}
/**
 * Standardised mean difference (Cohen's d) with Hedges' small-sample
 * correction, a large-sample confidence interval, the common-language effect
 * size (probability that a random draw from group 1 exceeds one from group 2)
 * and — when a margin is given — a TOST equivalence test on the raw mean
 * difference.
 */
export declare function effectSize(args: EffectSizeArgs): EffectSizeResult;
//# sourceMappingURL=core.d.ts.map