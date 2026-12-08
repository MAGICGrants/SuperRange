package config;

import java.math.BigInteger;

import org.bouncycastle.asn1.x9.X9ECParameters;
import org.bouncycastle.crypto.ec.CustomNamedCurves;
import org.bouncycastle.math.ec.ECCurve;
import org.bouncycastle.math.ec.ECPoint;

public class BouncyKey extends Key<ECPoint> {

	/**
	 * 
	 */
	private static final long serialVersionUID = 1L;

	private String keyName;
	private ECCurve curve;
	private BigInteger cf;

	public BouncyKey(String keyName) {

		this.keyName = keyName;

		switch (keyName) {
		case "secp256k1":
		case "secp384r1":
		case "secp521r1":
		case "curve25519":
			X9ECParameters parameters = CustomNamedCurves.getByName(keyName);
			this.curve = parameters.getCurve();
			this.n = parameters.getN();
			this.q = this.curve.getField().getCharacteristic();
			this.g = mapIntoCurve(BigInteger.valueOf(String.valueOf(Math.random()).hashCode()));
			this.h = mapIntoCurve(BigInteger.valueOf(String.valueOf(Math.random()).hashCode()));
			this.cf = parameters.getH();

			break;
		case "bn128":
			this.n = new BigInteger("21888242871839275222246405745257275088548364400416034343698204186575808495617");
			this.q = new BigInteger("21888242871839275222246405745257275088696311157297823662689037894645226208583");
			this.curve = new ECCurve.Fp(this.q, BigInteger.ZERO, BigInteger.valueOf(3), this.n, null);
			this.g = mapIntoCurve(BigInteger.valueOf(String.valueOf(Math.random()).hashCode()));
			this.h = mapIntoCurve(BigInteger.valueOf(String.valueOf(Math.random()).hashCode()));

			break;
		}
	}

	public ECPoint mapIntoCurve(BigInteger seed) {

		BigInteger y;

		switch (this.keyName) {

		case "secp256k1":
		case "secp384r1":
		case "secp521r1":

			BigInteger a = this.curve.getA().toBigInteger();
			BigInteger b = this.curve.getB().toBigInteger();

			seed = seed.mod(this.q).subtract(BigInteger.ONE).mod(this.q);

			do {
				seed = seed.add(BigInteger.ONE).mod(this.q);

				BigInteger ySquared = seed.modPow(BigInteger.valueOf(3), this.q).add(a.multiply(seed)).add(b)
						.mod(this.q);

				y = ySquared.modPow(this.q.add(BigInteger.ONE).divide(BigInteger.valueOf(4)), this.q);

				if (y.modPow(BigInteger.TWO, this.q).equals(ySquared)) {
					break;
				}
			} while (true);

			return this.curve.validatePoint(seed, y).normalize();

		case "curve25519":

			int fieldLen = (q.bitLength() + 7) / 8;

			BigInteger x = seed.mod(q).subtract(BigInteger.ONE).mod(q);

			while (true) {
				x = x.add(BigInteger.ONE).mod(q);

				byte[] xb = toFixedLength(x, fieldLen);

				// Try even y first, then odd y.
				for (int sign = 0; sign <= 1; sign++) {
					byte[] enc = new byte[1 + fieldLen];
					enc[0] = (byte) (sign == 0 ? 0x02 : 0x03);
					System.arraycopy(xb, 0, enc, 1, fieldLen);

					try {
						ECPoint P = curve.decodePoint(enc).normalize();

						// For Curve25519, cofactor is 8. Clear it.
						if (this.cf != null && !BigInteger.ONE.equals(this.cf)) {
							P = P.multiply(this.cf).normalize();
						}

						if (P.isInfinity()) {
							continue;
						}

						// Important sanity check: now P should be in the prime-order subgroup.
						if (n != null && !P.multiply(n).normalize().isInfinity()) {
							continue;
						}

						return P;
					} catch (IllegalArgumentException ex) {
						// x is not valid for this sign, try next.
					}
				}
			}

		case "bn128":
			seed = seed.mod(this.q).subtract(BigInteger.ONE);
			do {
				seed = seed.add(BigInteger.ONE);
				BigInteger ySquared = seed.pow(3).add(BigInteger.valueOf(3)).mod(this.q);
				y = ySquared.modPow((this.q.add(BigInteger.ONE)).divide(BigInteger.valueOf(4)), this.q);
				if (y.modPow(BigInteger.valueOf(2), this.q).equals(ySquared)) {
					break;
				}
			} while (true);

			return this.curve.validatePoint(seed, y);
		}

		return null;
	}

	private static byte[] toFixedLength(BigInteger x, int length) {
		byte[] raw = x.mod(BigInteger.ONE.shiftLeft(length * 8)).toByteArray();

		if (raw.length == length) {
			return raw;
		}

		byte[] out = new byte[length];

		if (raw.length > length) {
			System.arraycopy(raw, raw.length - length, out, 0, length);
		} else {
			System.arraycopy(raw, 0, out, length - raw.length, raw.length);
		}

		return out;
	}
}
