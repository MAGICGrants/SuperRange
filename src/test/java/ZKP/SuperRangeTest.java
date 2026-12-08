package ZKP;

import static org.junit.Assert.assertTrue;

import java.math.BigInteger;
import java.util.List;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

import org.junit.Before;
import org.junit.Test;

import com.google.common.collect.Lists;

import commitment.BouncyCommitment;
import commitment.Commiter;
import config.BouncyKey;
import config.CommiterConfig;
import structure.VectorP;
import zkp.TestConstants;
import zkp.range.superrange.SuperRange;

/**
 *
 * @author nanwang
 *
 */
public class SuperRangeTest {

	private Commiter commiter;
	private BouncyKey key;

	private int instances = 1;

	@Before
	public void init() {
		// this.key = new BouncyKey("curve25519");
		this.key = new BouncyKey("bn128");
		//this.key = new BouncyKey("secp256k1");

		CommiterConfig.getInstance().init(this.key);
		this.commiter = CommiterConfig.getInstance().getCommiter();
	}
	
	private static int nextPowerOfTwo(int value) {
		if (value <= 0 || value > (1 << 30)) {
			throw new IllegalArgumentException("Dimension must be between 1 and 2^30");
		}
		return value == 1 ? 1 : Integer.highestOneBit(value - 1) << 1;
	}

	@Test
	public void testSuperRange() {

		int size = 7;
		int length = 16;
		int base = 16;

		int num_generators = nextPowerOfTwo(size * length + base);

		VectorP gs = VectorP.from(IntStream.range(0, num_generators)
				.mapToObj(i -> new BouncyCommitment(this.key.mapIntoCurve(
						BigInteger.valueOf(String.valueOf(Math.random() + System.nanoTime()).hashCode()))))
				.collect(Collectors.toList()));

		VectorP hs = VectorP.from(IntStream.range(0, num_generators)
				.mapToObj(i -> new BouncyCommitment(this.key.mapIntoCurve(
						BigInteger.valueOf(String.valueOf(Math.random() + System.nanoTime()).hashCode()))))
				.collect(Collectors.toList()));

		for (int i = 0; i < this.instances; i++) {

			List<BigInteger> vs = Lists.newLinkedList();
			for (int j = 0; j < size; j++) {
				BigInteger v = this.commiter.randWithBits(64);
				vs.add(v);
			}

			SuperRange zkp = new SuperRange(vs, gs, hs);

			assertTrue(zkp.verify());

			SuperRange.counter++;
		}

		System.out.println("SuperRange Prove Time:"
				+ SuperRange.ptime / (instances - TestConstants.WARMUPS) / TestConstants.NANO_TO_MILLIS);
		System.out.println("SuperRange Verify Time:"
				+ SuperRange.vtime / (instances - TestConstants.WARMUPS) / TestConstants.NANO_TO_MILLIS);
	}
}
