package utils;

import java.math.BigInteger;
import java.security.SecureRandom;

public class CryptoGenerator {

    private static final SecureRandom RNG = new SecureRandom();
    private static final int PRIME_CERTAINTY = 128;

    private CryptoGenerator() {
    }

    /**
     * Generates a safe prime q = 2p + 1,
     * where p is a prime of the specified bit length.
     */
    public static BigInteger genSafePrimes(int bitLength) {
        if (bitLength < 2) {
            throw new IllegalArgumentException(
                    "Prime bit length must be at least 2");
        }

        while (true) {
            BigInteger p = BigInteger.probablePrime(bitLength, RNG);
            BigInteger q = p.multiply(BigInteger.TWO)
                            .add(BigInteger.ONE);

            if (q.isProbablePrime(PRIME_CERTAINTY)) {
                return q;
            }
        }
    }

    /**
     * Samples a uniformly distributed integer from Z_q.
     */
    public static BigInteger getRandomModQ(BigInteger q) {
        validateModulus(q);

        while (true) {
            BigInteger candidate =
                    new BigInteger(q.bitLength(), RNG);

            if (candidate.compareTo(q) < 0) {
                return candidate;
            }
        }
    }

    /**
     * Samples a non-negative integer smaller than 2^nbits.
     */
    public static BigInteger getRandomWithBits(int nbits) {
        if (nbits < 0) {
            throw new IllegalArgumentException(
                    "Bit length must be non-negative");
        }

        return new BigInteger(nbits, RNG);
    }

    /**
     * Samples a random integer with a reduced bit length.
     */
    public static BigInteger getRandomBeta(BigInteger q) {
        validateModulus(q);

        int bits = q.bitLength() - 4;

        if (bits < 0) {
            throw new IllegalArgumentException(
                    "Modulus bit length must be at least 4");
        }

        return getRandomWithBits(bits);
    }

    /**
     * Samples a uniformly distributed integer from Z_q^*.
     */
    public static BigInteger getRandomModQStar(BigInteger q) {
        validateModulus(q);

        if (q.equals(BigInteger.ONE)) {
            throw new IllegalArgumentException(
                    "Modulus must be greater than one");
        }

        while (true) {
            BigInteger candidate = getRandomModQ(q);

            if (candidate.gcd(q).equals(BigInteger.ONE)) {
                return candidate;
            }
        }
    }

    /**
     * Tests membership in the multiplicative group Z_q^*.
     */
    public static boolean inModQStar(BigInteger a, BigInteger q) {
        return inModQ(a, q)
                && a.signum() > 0
                && a.gcd(q).equals(BigInteger.ONE);
    }

    /**
     * Tests membership in the canonical representation of Z_q.
     */
    public static boolean inModQ(BigInteger a, BigInteger q) {
        return q.signum() > 0
                && a.signum() >= 0
                && a.compareTo(q) < 0;
    }

    private static void validateModulus(BigInteger q) {
        if (q == null || q.signum() <= 0) {
            throw new IllegalArgumentException(
                    "Modulus must be positive");
        }
    }
}