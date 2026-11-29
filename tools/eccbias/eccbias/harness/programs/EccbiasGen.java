// eccbias key generator for the JVM: one JSON record per key on stdout, in the eccbias program format
// {"d": hex, "x": hex, "y": hex, "pub": hex, "sec1": hex, "pkcs8": hex, "sigs": [DER hex, ...]}.
// Weierstrass d, x, y are big-endian integers; X25519/Ed25519 d and pub are the raw stored bytes.
//
//   java [-cp bcprov.jar] EccbiasGen.java <sunec|bc> <curve> <count> [message hex ...]
//
// sunec: java.security KeyPairGenerator / Signature (SHA256withECDSA, random k).
// bc:    Bouncy Castle lightweight API (ECKeyPairGenerator, ECDSASigner with random k,
//        X25519/Ed25519 PrivateKeyParameters), compiled reflectively so sunec runs without the jar.
import java.math.BigInteger;
import java.security.*;
import java.security.interfaces.*;
import java.security.spec.*;
import java.util.*;

public class EccbiasGen {
    static String hex(byte[] b) { StringBuilder s = new StringBuilder(); for (byte x : b) s.append(String.format("%02x", x)); return s.toString(); }
    static String hex(BigInteger v) { return v.toString(16); }
    static byte[] unhex(String h) { byte[] b = new byte[h.length() / 2]; for (int i = 0; i < b.length; i++) b[i] = (byte) Integer.parseInt(h.substring(2 * i, 2 * i + 2), 16); return b; }
    static byte[] tail(byte[] b, int n) { return Arrays.copyOfRange(b, b.length - n, b.length); }

    // DER INTEGER / SEQUENCE for r, s (minimal, sign byte when the top bit is set)
    static byte[] derInt(BigInteger v) { byte[] b = v.toByteArray(); byte[] out = new byte[b.length + 2]; out[0] = 2; out[1] = (byte) b.length; System.arraycopy(b, 0, out, 2, b.length); return out; }
    static byte[] derSig(BigInteger r, BigInteger s) {
        byte[] a = derInt(r), c = derInt(s); byte[] out = new byte[a.length + c.length + 2];
        out[0] = 0x30; out[1] = (byte) (a.length + c.length); System.arraycopy(a, 0, out, 2, a.length); System.arraycopy(c, 0, out, 2 + a.length, c.length); return out;
    }

    static String jcaCurve(String c) {
        switch (c) { case "P-256": return "secp256r1"; case "P-384": return "secp384r1"; case "P-521": return "secp521r1"; case "secp256k1": return "secp256k1"; default: return null; }
    }

    static void sunec(String curve, int count, List<byte[]> msgs) throws Exception {
        for (int i = 0; i < count; i++) {
            StringBuilder o = new StringBuilder("{");
            if (curve.equals("X25519") || curve.equals("Ed25519")) {
                KeyPairGenerator g = KeyPairGenerator.getInstance(curve);
                KeyPair kp = g.generateKeyPair();
                byte[] p8 = kp.getPrivate().getEncoded();
                // PKCS#8 for both ends with the 32 raw bytes (RFC 8410: OCTET STRING inside OCTET STRING)
                o.append("\"d\":\"").append(hex(tail(p8, 32))).append("\",");
                o.append("\"pub\":\"").append(hex(tail(kp.getPublic().getEncoded(), 32))).append("\",");
                o.append("\"pkcs8\":\"").append(hex(p8)).append("\"}");
            } else {
                KeyPairGenerator g = KeyPairGenerator.getInstance("EC");
                g.initialize(new ECGenParameterSpec(jcaCurve(curve)));
                KeyPair kp = g.generateKeyPair();
                ECPrivateKey sk = (ECPrivateKey) kp.getPrivate(); ECPublicKey pk = (ECPublicKey) kp.getPublic();
                o.append("\"d\":\"").append(hex(sk.getS())).append("\",");
                o.append("\"x\":\"").append(hex(pk.getW().getAffineX())).append("\",");
                o.append("\"y\":\"").append(hex(pk.getW().getAffineY())).append("\",");
                o.append("\"pkcs8\":\"").append(hex(sk.getEncoded())).append("\",\"sigs\":[");
                for (int m = 0; m < msgs.size(); m++) {
                    Signature s = Signature.getInstance("SHA256withECDSA"); s.initSign(sk); s.update(msgs.get(m));
                    o.append(m > 0 ? "," : "").append("\"").append(hex(s.sign())).append("\"");
                }
                o.append("]}");
            }
            System.out.println(o);
        }
    }

    // Bouncy Castle through reflection: the class compiles and runs `sunec` without bcprov on the class path
    static Object newInst(String cls, Class<?>[] types, Object... args) throws Exception { return Class.forName(cls).getConstructor(types).newInstance(args); }
    static Object call(Object o, String m, Class<?>[] types, Object... args) throws Exception { return o.getClass().getMethod(m, types).invoke(o, args); }
    static Object call0(Object o, String m) throws Exception { return o.getClass().getMethod(m).invoke(o); }

    static void bc(String curve, int count, List<byte[]> msgs) throws Exception {
        SecureRandom rnd = new SecureRandom();
        for (int i = 0; i < count; i++) {
            StringBuilder o = new StringBuilder("{");
            if (curve.equals("X25519") || curve.equals("Ed25519")) {
                String cls = curve.equals("X25519") ? "org.bouncycastle.crypto.params.X25519PrivateKeyParameters" : "org.bouncycastle.crypto.params.Ed25519PrivateKeyParameters";
                Object sk = newInst(cls, new Class<?>[]{SecureRandom.class}, rnd);
                byte[] d = (byte[]) call0(sk, "getEncoded");
                byte[] pub = (byte[]) call0(call0(sk, "generatePublicKey"), "getEncoded");
                o.append("\"d\":\"").append(hex(d)).append("\",\"pub\":\"").append(hex(pub)).append("\"}");
            } else {
                Object x9 = Class.forName("org.bouncycastle.crypto.ec.CustomNamedCurves").getMethod("getByName", String.class).invoke(null, jcaCurve(curve));
                Class<?> ecCurve = Class.forName("org.bouncycastle.math.ec.ECCurve"), ecPoint = Class.forName("org.bouncycastle.math.ec.ECPoint");
                Object dom = newInst("org.bouncycastle.crypto.params.ECDomainParameters", new Class<?>[]{ecCurve, ecPoint, BigInteger.class, BigInteger.class},
                        call0(x9, "getCurve"), call0(x9, "getG"), call0(x9, "getN"), call0(x9, "getH"));
                Object gen = newInst("org.bouncycastle.crypto.generators.ECKeyPairGenerator", new Class<?>[]{});
                Object kgp = newInst("org.bouncycastle.crypto.params.ECKeyGenerationParameters", new Class<?>[]{dom.getClass(), SecureRandom.class}, dom, rnd);
                call(gen, "init", new Class<?>[]{Class.forName("org.bouncycastle.crypto.KeyGenerationParameters")}, kgp);
                Object kp = call0(gen, "generateKeyPair");
                Object priv = call0(kp, "getPrivate"), pub = call0(kp, "getPublic");
                BigInteger d = (BigInteger) call0(priv, "getD");
                Object q = call0(call0(pub, "getQ"), "normalize");
                BigInteger x = (BigInteger) call0(call0(q, "getAffineXCoord"), "toBigInteger");
                BigInteger y = (BigInteger) call0(call0(q, "getAffineYCoord"), "toBigInteger");
                o.append("\"d\":\"").append(hex(d)).append("\",\"x\":\"").append(hex(x)).append("\",\"y\":\"").append(hex(y)).append("\",\"sigs\":[");
                Class<?> cp = Class.forName("org.bouncycastle.crypto.CipherParameters");
                for (int m = 0; m < msgs.size(); m++) {
                    Object signer = newInst("org.bouncycastle.crypto.signers.ECDSASigner", new Class<?>[]{});   // random k
                    Object pwr = newInst("org.bouncycastle.crypto.params.ParametersWithRandom", new Class<?>[]{cp, SecureRandom.class}, priv, rnd);
                    call(signer, "init", new Class<?>[]{boolean.class, cp}, true, pwr);
                    byte[] h = MessageDigest.getInstance("SHA-256").digest(msgs.get(m));
                    BigInteger[] rs = (BigInteger[]) call(signer, "generateSignature", new Class<?>[]{byte[].class}, (Object) h);
                    o.append(m > 0 ? "," : "").append("\"").append(hex(derSig(rs[0], rs[1]))).append("\"");
                }
                o.append("]}");
            }
            System.out.println(o);
        }
    }

    public static void main(String[] a) throws Exception {
        String mode = a[0], curve = a[1]; int count = Integer.parseInt(a[2]);
        List<byte[]> msgs = new ArrayList<>(); for (int i = 3; i < a.length; i++) msgs.add(unhex(a[i]));
        if (mode.equals("version")) {
            System.out.println(System.getProperty("java.version"));
            try { Object p = Class.forName("org.bouncycastle.jce.provider.BouncyCastleProvider").getConstructor().newInstance();
                  // the provider's version is a double (1.80 prints as "1.8"); prefer the jar manifest's version
                  String v = p.getClass().getPackage().getImplementationVersion();
                  System.out.println(v != null ? v : ((java.security.Provider) p).getVersionStr()); } catch (Throwable t) { System.out.println("none"); }
            return;
        }
        if (mode.equals("sunec")) sunec(curve, count, msgs); else bc(curve, count, msgs);
    }
}
