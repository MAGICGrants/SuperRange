package zkp.range.superrange;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedList;
import java.util.List;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

import com.google.common.collect.Lists;

import commitment.Commitment;
import structure.VectorB;
import structure.VectorP;
import utils.HashUtils;
import zkp.PedersenZKP;
import zkp.TestConstants;

/**
 * 
 * @author nanwang
 *
 */
public class SuperRange extends PedersenZKP {

	private static final long serialVersionUID = 2L;

	private static final int LENGTH = 16;
	private static final int MAX_AGGREGATION_SIZE = 16;
	private static final BigInteger BASE = BigInteger.valueOf(16);

	private final List<Commitment> Vs = Lists.newLinkedList();

	private Commitment Q;
	private Commitment F;
	private Commitment A;
	private Commitment B;

	private BigInteger zeta;
	private BigInteger eta;
	private BigInteger epsilon = BigInteger.ZERO;

	private final List<Commitment> Ls = Lists.newLinkedList();
	private final List<Commitment> Rs = Lists.newLinkedList();

	private final VectorP gs;
	private final VectorP hs;

	private final int size;
	private final VectorB BASES;

	public static int counter = 0;
	public static long ptime = 0;
	public static long vtime = 0;

	public SuperRange(List<BigInteger> vs, VectorP gs, VectorP hs) {

		this.size = vs.size();

		if (this.size < 1 || this.size > MAX_AGGREGATION_SIZE) {
			throw new IllegalArgumentException("The aggregation size must be between 1 and " + MAX_AGGREGATION_SIZE);
		}

		int paddedCount = paddedAggregationSize(this.size);

		int digitCount = LENGTH * paddedCount;
		int dimension = digitCount + BASE.intValue();
		if (gs.size() != dimension || hs.size() != dimension) {
			throw new IllegalArgumentException("Both generator vectors must have dimension " + dimension);
		}

		this.gs = gs;
		this.hs = hs;

		this.BASES = VectorB.from(
				IntStream.range(0, BASE.intValue()).mapToObj(i -> BASE.pow(i).mod(this.n)).collect(Collectors.toList()),
				this.n);

		List<BigInteger> rvs = Lists.newLinkedList();
		for (int i = 0; i < this.size; i++) {
			BigInteger rv = this.commiter.rand();
			this.Vs.add(this.commiter.commitTo(vs.get(i), rv));
			rvs.add(rv);
		}

		long strt = System.nanoTime();

		List<Commitment> targets = paddedTargets(paddedCount);
		List<BigInteger> paddedValues = new ArrayList<>(vs);
		List<BigInteger> zeros = Collections.nCopies(paddedCount - this.size, BigInteger.ZERO);
		paddedValues.addAll(zeros);
		rvs.addAll(zeros);

		List<BigInteger> dsL = Lists.newLinkedList();
		for (BigInteger value : paddedValues) {
			dsL.addAll(toBase16Digits(value));
		}

		List<BigInteger> msL = countMultiplicity(dsL);

		List<BigInteger> gsExponents = new LinkedList<>();
		gsExponents.addAll(dsL);
		gsExponents.addAll(msL);

		VectorB dsV = VectorB.from(dsL, this.n);
		VectorB msV = VectorB.from(msL, this.n);

		BigInteger ra = this.commiter.rand();
		this.Q = this.gs.mulBAndSum(VectorB.from(gsExponents, this.n)).add(this.commiter.mulH(ra));

		BigInteger x = HashUtils.hash(targets, this.Q).mod(this.n);

		VectorB rsV = dsV.addConstant(x).inverse();
		BigInteger rd = this.commiter.rand();
		this.F = this.hs.subVector(0, digitCount).mulBAndSum(rsV).add(this.commiter.mulH(rd));

		BigInteger y = HashUtils.hash(Arrays.asList(this.F), x).mod(this.n);
		BigInteger z = HashUtils.hash(y).mod(this.n);
		BigInteger z2 = z.multiply(z).mod(this.n);
		BigInteger zInv = z.modInverse(this.n);

		/*
		 * The protocol uses y-powers over the complete vector d || m. Keep the digit
		 * and multiplicity segments explicit because they use different generator
		 * scalings in the verification equation.
		 */
		VectorB ys = VectorB.powerNWithSeed(dimension, y, y, this.n);
		VectorB yInvs = ys.inverse();
		VectorB ysDigits = ys.subVector(0, digitCount);
		VectorB ysMultiplicities = ys.subVector(digitCount, dimension);
		VectorB yInvsDigits = yInvs.subVector(0, digitCount);
		List<BigInteger> z2s = VectorB.powerNWithSeed(paddedCount, z2, z, this.n).getList();

		VectorB tmpsForF1 = VectorB.from(Lists.newLinkedList(), this.n);
		for (int i = 0; i < paddedCount; i++) {
			tmpsForF1 = tmpsForF1.append(BASES.mulConstant(z2s.get(i)));
		}

		VectorB alphaDigits = dsV.addConstant(x).sub(yInvsDigits.mulConstant(zInv));
		VectorB alphaMultiplicities = msV.add(ysMultiplicities);
		VectorB alphas = alphaDigits.append(alphaMultiplicities);

		VectorB betaMultiplicities = VectorB.from(IntStream.range(0, BASE.intValue())
				.mapToObj(i -> BigInteger.valueOf(i).add(x).modInverse(this.n)).collect(Collectors.toList()), this.n);

		VectorB betaDigits = rsV.mul(ysDigits.mulConstant(z)).add(tmpsForF1);
		VectorB betas = betaDigits.append(betaMultiplicities);

		BigInteger u = HashUtils.hash(z).mod(this.n);
		BigInteger u2 = u.multiply(u).mod(this.n);

		for (int i = 0; i < paddedCount; i++) {
			this.epsilon = this.epsilon.add(rvs.get(i).multiply(z2s.get(i)));
		}
		this.epsilon = this.epsilon.multiply(u2).add(rd.multiply(u)).add(ra).mod(this.n);

		VectorP initialGs = this.gs;
		VectorP initialHs = this.hs.subVector(0, digitCount).mulB(yInvsDigits.mulConstant(zInv.multiply(u).mod(this.n)))
				.append(this.hs.subVector(digitCount, dimension).mulB(u));

		compress(initialGs, initialHs, alphas, betas, this.commiter.mulG(u2), u);

		long end = System.nanoTime();

		if (counter >= TestConstants.WARMUPS) {
			ptime += end - strt;
		}
	}

	private void compress(VectorP currentGs, VectorP currentHs, VectorB alphas, VectorB betas, Commitment g,
			BigInteger challenge) {

		int currentSize = alphas.size();

		if (betas.size() != currentSize || currentGs.size() != currentSize || currentHs.size() != currentSize) {
			throw new IllegalStateException("The vector dimensions are inconsistent");
		}

		if (!isPowerOfTwo(currentSize)) {
			throw new IllegalStateException("Compression requires a power-of-two dimension");
		}

		if (currentSize == 1) {
			BigInteger gamma = this.commiter.rand();
			BigInteger theta = this.commiter.rand();
			BigInteger rhoA = this.commiter.rand();
			BigInteger rhoB = this.commiter.rand();

			BigInteger alpha = alphas.getList().get(0);
			BigInteger beta = betas.getList().get(0);

			BigInteger tmpA = alpha.multiply(theta).add(beta.multiply(gamma)).mod(this.n);

			this.A = currentGs.getList().get(0).mul(gamma).add(currentHs.getList().get(0).mul(theta)).add(g.mul(tmpA))
					.add(this.commiter.mulH(rhoA));

			this.B = g.mul(gamma.multiply(theta).mod(this.n)).add(this.commiter.mulH(rhoB));

			BigInteger e = HashUtils.hash(Arrays.asList(this.A, this.B), challenge).mod(this.n);

			BigInteger e2 = e.multiply(e).mod(this.n);
			BigInteger eInv = e.modInverse(this.n);

			this.zeta = alpha.multiply(eInv).add(gamma).mod(this.n);
			this.eta = beta.multiply(eInv).add(theta).mod(this.n);
			this.epsilon = this.epsilon.add(rhoA.multiply(e)).add(rhoB.multiply(e2)).mod(this.n);

			return;
		}

		// Fold the complete vector at every round.
		int halfSize = currentSize / 2;

		VectorP gsL = currentGs.subVector(0, halfSize);
		VectorP gsR = currentGs.subVector(halfSize, currentSize);
		VectorP hsL = currentHs.subVector(0, halfSize);
		VectorP hsR = currentHs.subVector(halfSize, currentSize);

		VectorB alphasL = alphas.subVector(0, halfSize);
		VectorB alphasR = alphas.subVector(halfSize, currentSize);
		VectorB betasL = betas.subVector(0, halfSize);
		VectorB betasR = betas.subVector(halfSize, currentSize);

		BigInteger sL = alphasL.innerProd(betasR).mod(this.n);
		BigInteger sR = alphasR.innerProd(betasL).mod(this.n);

		BigInteger wL = this.commiter.rand();
		BigInteger wR = this.commiter.rand();

		Commitment L = gsR.mulBAndSum(alphasL).add(hsL.mulBAndSum(betasR)).add(g.mul(sL)).add(this.commiter.mulH(wL));

		Commitment R = gsL.mulBAndSum(alphasR).add(hsR.mulBAndSum(betasL)).add(g.mul(sR)).add(this.commiter.mulH(wR));

		BigInteger c = HashUtils.hash(Arrays.asList(L, R), challenge).mod(this.n);
		BigInteger cInv = c.modInverse(this.n);

		this.epsilon = this.epsilon.add(wL.multiply(cInv)).add(wR.multiply(c)).mod(this.n);

		this.Ls.add(L);
		this.Rs.add(R);

		VectorB alphasPrime = alphasL.add(alphasR.mulConstant(c));
		VectorB betasPrime = betasL.add(betasR.mulConstant(cInv));
		VectorP gsPrime = gsL.addP(gsR.mulB(cInv));
		VectorP hsPrime = hsL.addP(hsR.mulB(c));

		compress(gsPrime, hsPrime, alphasPrime, betasPrime, g, c);
	}

	@Override
	public boolean verify() {

		long strt = System.nanoTime();

		if (this.size < 1 || this.size > MAX_AGGREGATION_SIZE || this.Vs.size() != this.size) {
			return false;
		}

		int paddedCount = paddedAggregationSize(this.size);
		int digitCount = LENGTH * paddedCount;
		int dimension = digitCount + BASE.intValue();
		int expectedRounds = log2PowerOfTwo(dimension);

		if (this.gs.size() != dimension || this.hs.size() != dimension || this.Ls.size() != expectedRounds
				|| this.Rs.size() != expectedRounds) {
			return false;
		}

		List<Commitment> targets = paddedTargets(paddedCount);
		BigInteger x = HashUtils.hash(targets, this.Q).mod(this.n);
		BigInteger y = HashUtils.hash(Arrays.asList(this.F), x).mod(this.n);
		BigInteger z = HashUtils.hash(y).mod(this.n);
		BigInteger z2 = z.multiply(z).mod(this.n);
		BigInteger zInv = z.modInverse(this.n);

		VectorB ys = VectorB.powerNWithSeed(dimension, y, y, this.n);
		VectorB yInvs = ys.inverse();
		VectorB ysDigits = ys.subVector(0, digitCount);
		VectorB ysMultiplicities = ys.subVector(digitCount, dimension);
		VectorB yInvsDigits = yInvs.subVector(0, digitCount);

		BigInteger u = HashUtils.hash(z).mod(this.n);
		BigInteger u2 = u.multiply(u).mod(this.n);

		Commitment ret2 = this.commiter.getIdentity();

		List<BigInteger> cs = Lists.newLinkedList();

		BigInteger challenge = u;
		for (int i = 0; i < expectedRounds; i++) {
			Commitment L = this.Ls.get(i);
			Commitment R = this.Rs.get(i);

			BigInteger c = HashUtils.hash(Arrays.asList(L, R), challenge).mod(this.n);
			BigInteger cInv = c.modInverse(this.n);
			challenge = c;
			cs.add(c);

			ret2 = ret2.add(L.mul(cInv)).add(R.mul(c));
		}

		BigInteger e = HashUtils.hash(Arrays.asList(this.A, this.B), challenge).mod(this.n);
		BigInteger e2 = e.multiply(e).mod(this.n);

		VectorB[] foldingScalarVectors = foldingScalars(dimension, cs);
		VectorB gsFoldingScalars = foldingScalarVectors[0];
		VectorB hsFoldingScalars = foldingScalarVectors[1];

		BigInteger ip = this.zeta.multiply(this.eta).multiply(e2).mod(this.n);

		VectorB gsExpos = gsFoldingScalars.mulConstant(this.zeta.multiply(e).mod(this.n));

		VectorB hsExpos = hsFoldingScalars.mulConstant(this.eta.multiply(e).mod(this.n));
		VectorB digitHSExpos = hsExpos.subVector(0, digitCount)
				.mul(yInvsDigits.mulConstant(zInv.multiply(u).mod(this.n)));
		VectorB multiplicityHSExpos = hsExpos.subVector(digitCount, dimension).mulConstant(u);

		VectorB digitGCorrections = yInvsDigits.mulConstant(zInv).negate().addConstant(x);
		VectorB multiplicityGCorrections = ysMultiplicities;
		VectorB gCorrections = digitGCorrections.append(multiplicityGCorrections);

		List<BigInteger> z2s = VectorB.powerNWithSeed(paddedCount, z2, z, this.n).getList();
		VectorB tmps2 = VectorB.from(Lists.newLinkedList(), this.n);

		for (int i = 0; i < paddedCount; i++) {
			tmps2 = tmps2.append(BASES.mulConstant(z2s.get(i)));
		}

		VectorB tmps3 = VectorB.from(IntStream.range(0, BASE.intValue())
				.mapToObj(i -> BigInteger.valueOf(i).add(x).modInverse(this.n)).collect(Collectors.toList()), this.n);

		BigInteger delta = ysDigits.sum().multiply(z).add(ysMultiplicities.innerProd(tmps3))
				.add(digitGCorrections.innerProd(tmps2)).mod(this.n);

		ret2 = this.Q.add(this.F.mul(u))
				.add(VectorP.from(targets).mulBAndSum(VectorB.from(z2s, this.n).mulConstant(u2)))
				.add(this.commiter.mulH(this.epsilon.negate().mod(this.n))).add(this.A.mul(e)).add(this.B.mul(e2))
				.add(ret2);

		VectorB digitHCorrections = tmps2.mul(yInvsDigits.mulConstant(zInv.multiply(u).mod(this.n)));
		VectorB multiplicityHCorrections = tmps3.mulConstant(u);
		VectorB finalHSExpos = digitHSExpos.sub(digitHCorrections)
				.append(multiplicityHSExpos.sub(multiplicityHCorrections));

		Commitment ret1 = this.gs.mulBAndSum(gsExpos.sub(gCorrections)).add(this.hs.mulBAndSum(finalHSExpos))
				.add(this.commiter.mulG(ip.subtract(delta).multiply(u2).mod(this.n)));

		long end = System.nanoTime();

		if (counter >= TestConstants.WARMUPS) {
			vtime += end - strt;
		}

		return ret1.equals(ret2);
	}

	private VectorB[] foldingScalars(int paddedDimension, List<BigInteger> challenges) {

		int expectedRounds = log2PowerOfTwo(paddedDimension);
		if (challenges.size() != expectedRounds) {
			throw new IllegalArgumentException("Dimension and challenge count are inconsistent");
		}

		BigInteger[] challengeArray = challenges.toArray(new BigInteger[0]);
		BigInteger[] challengeInverses = batchInvert(challengeArray);

		BigInteger[] gScalars = new BigInteger[paddedDimension];
		BigInteger[] hScalars = new BigInteger[paddedDimension];
		gScalars[0] = BigInteger.ONE;
		hScalars[0] = BigInteger.ONE;

		// Reverse all full-vector folds, from the last challenge to the first.
		int currentDimension = 1;
		for (int i = challengeArray.length - 1; i >= 0; i--) {
			expandFullFoldScalars(gScalars, hScalars, currentDimension, challengeArray[i], challengeInverses[i]);
			currentDimension <<= 1;
		}

		return new VectorB[] { VectorB.from(Arrays.asList(gScalars), this.n),
				VectorB.from(Arrays.asList(hScalars), this.n) };
	}

	private void expandFullFoldScalars(BigInteger[] gScalars, BigInteger[] hScalars, int outputDimension,
			BigInteger challenge, BigInteger challengeInverse) {

		for (int i = 0; i < outputDimension; i++) {
			gScalars[outputDimension + i] = gScalars[i].multiply(challengeInverse).mod(this.n);
			hScalars[outputDimension + i] = hScalars[i].multiply(challenge).mod(this.n);
		}
	}

	private BigInteger[] batchInvert(BigInteger[] values) {

		BigInteger[] prefixProducts = new BigInteger[values.length];
		BigInteger product = BigInteger.ONE;

		for (int i = 0; i < values.length; i++) {
			BigInteger value = values[i].mod(this.n);
			if (value.signum() == 0) {
				throw new IllegalArgumentException("A folding challenge must be non-zero");
			}

			prefixProducts[i] = product;
			product = product.multiply(value).mod(this.n);
		}

		BigInteger productInverse = product.modInverse(this.n);
		BigInteger[] inverses = new BigInteger[values.length];

		for (int i = values.length - 1; i >= 0; i--) {
			BigInteger value = values[i].mod(this.n);
			inverses[i] = productInverse.multiply(prefixProducts[i]).mod(this.n);
			productInverse = productInverse.multiply(value).mod(this.n);
		}

		return inverses;
	}

	private static int log2PowerOfTwo(int value) {
		if (value <= 0 || (value & (value - 1)) != 0) {
			throw new IllegalArgumentException("Value must be a power of two");
		}

		return Integer.numberOfTrailingZeros(value);
	}

	// With 16 digits and 16 multiplicities, dimension = 16 * (paddedCount + 1).
	private static int paddedAggregationSize(int count) {
		return nextPowerOfTwo(count + 1) - 1;
	}

	// Only the original commitments are stored. Both parties derive the same
	// identity suffix.
	private List<Commitment> paddedTargets(int paddedCount) {
		List<Commitment> targets = new ArrayList<>(paddedCount);
		targets.addAll(this.Vs);
		targets.addAll(Collections.nCopies(paddedCount - this.size, this.commiter.getIdentity()));
		return targets;
	}

	private static boolean isPowerOfTwo(int value) {
		return value > 0 && (value & (value - 1)) == 0;
	}

	private static int nextPowerOfTwo(int value) {
		if (value <= 0 || value > (1 << 30)) {
			throw new IllegalArgumentException("Dimension must be between 1 and 2^30");
		}
		return value == 1 ? 1 : Integer.highestOneBit(value - 1) << 1;
	}

	private static List<BigInteger> toBase16Digits(BigInteger v) {

		if (v.signum() < 0) {
			throw new IllegalArgumentException("Input must be non-negative");
		}

		List<BigInteger> digits = new LinkedList<>();

		for (int i = 0; i < LENGTH; i++) {
			digits.add(v.mod(BASE));
			v = v.divide(BASE);
		}

		if (v.signum() != 0) {
			throw new IllegalArgumentException("Input is too large for 16 base-16 digits");
		}

		return digits;
	}

	private List<BigInteger> countMultiplicity(List<BigInteger> digits) {

		List<BigInteger> counts = new ArrayList<>(Collections.nCopies(BASE.intValue(), BigInteger.ZERO));

		for (BigInteger digit : digits) {
			int d = digit.intValueExact();

			if (d < 0 || d >= BASE.intValue()) {
				throw new IllegalArgumentException("Digit must be between 0 and 15");
			}

			counts.set(d, counts.get(d).add(BigInteger.ONE));
		}

		return counts;
	}
}
