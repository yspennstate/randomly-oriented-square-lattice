// Lower bounds for block probabilities, in integer arithmetic (every division rounds down).
//
//   block lattice A B N T w s K G K2   arc model: east/north arcs open w.p. A/32768, west/south B/32768
//   block chain   P Q N T w s K G K2   chain on Z: 0, P/2^30, Q/2^30 for 0, 1, 2 occupied parents
//
// Admissible input in a window of w places: some occupied place among the s nearest the centre, and
// either at least K2 occupied places, or at least K with last minus first at least G.
//
// A value v stands for the probability v / 2^30. Output: alpha1 = min over one admissible input,
// alpha2 = min over the union of a left and a right input. Option "dump FILE" writes V_0.
using System;
using System.Collections.Generic;
using System.IO;

class Block
{
    const int SH = 30;
    const ulong ONE = 1UL << SH;
    static int N, T, w, s, K, G, K2;
    static ulong pa, pc;            // lattice: a and a*b
    static ulong chP, chQ;          // chain

    // One level of the arc model, even parity. V has 2^N entries, W is work space of 2^(N+1).
    static unsafe void LatticeLevel(uint[] V, uint[] W)
    {
        int half = 1 << N;
        Array.Copy(V, 0, W, 0, half);           // T_N with m = 0 : bit N-1 is r
        Array.Clear(W, half, half);             // m = 1 impossible at the right end
        fixed (uint* w0 = W)
        {
            for (int i = N - 1; i >= 1; i--)
            {
                int b0 = 1 << (i - 1);          // bit A'_{i-1} -> r_{i-1}
                int nlow = b0;
                int nhigh = 1 << (N - i - 1);
                for (int hi = 0; hi < nhigh; hi++)
                {
                    uint* p = w0 + ((long)hi << (i + 2));
                    for (int lo = 0; lo < nlow; lo++)
                    {
                        // x[v, r_i, m_i], v = A'_{i-1}
                        ulong x000 = p[lo], x100 = p[lo + b0], x010 = p[lo + 2 * b0], x110 = p[lo + 3 * b0];
                        ulong x001 = p[lo + 4 * b0], x101 = p[lo + 5 * b0], x011 = p[lo + 6 * b0], x111 = p[lo + 7 * b0];
                        // names are x[v][r][m]
                        // input bit A_i = 0 ---------------------------------------------------
                        // r_{i-1}=0, m_{i-1}=0 : r_i = 0 ; P(m_{i-1}=0 | m_i) = 1 if m_i=0, 1-c if m_i=1
                        ulong y000 = x000 + (((ONE - pc) * x001) >> SH);
                        // r_{i-1}=1 (v=1), m_{i-1}=0 : r_i ~ c
                        ulong z0 = ((ONE - pc) * x100 + pc * x110) >> SH;
                        ulong z1 = ((ONE - pc) * x101 + pc * x111) >> SH;
                        ulong y100 = z0 + (((ONE - pc) * z1) >> SH);
                        // r_{i-1}=0, m_{i-1}=1 (v=1) : r_i = 0 ; needs m_i = 1, weight c
                        ulong y010 = (pc * x101) >> SH;
                        // r_{i-1}=1, m_{i-1}=1
                        ulong y110 = (pc * z1) >> SH;
                        // input bit A_i = 1 ---------------------------------------------------
                        // r_i ~ a, m_{i-1} ~ a independent of m_i
                        ulong u00 = ((ONE - pa) * x000 + pa * x010) >> SH;   // v=0, m_i=0
                        ulong u01 = ((ONE - pa) * x001 + pa * x011) >> SH;   // v=0, m_i=1
                        ulong u10 = ((ONE - pa) * x100 + pa * x110) >> SH;   // v=1, m_i=0
                        ulong u11 = ((ONE - pa) * x101 + pa * x111) >> SH;   // v=1, m_i=1
                        ulong s0 = u00 + u01, s1 = u10 + u11;                // may exceed ONE before weighting
                        ulong y001 = ((ONE - pa) * s0) >> SH;                // r=0, m=0 (v=0)
                        ulong y101 = ((ONE - pa) * s1) >> SH;                // r=1, m=0 (v=1)
                        ulong y011 = (pa * s1) >> SH;                        // r=0, m=1 (v=1)
                        ulong y111 = y011;                                   // r=1, m=1 (v=1)
                        // store y[r_{i-1}][m_{i-1}][A_i]
                        p[lo] = (uint)y000; p[lo + b0] = (uint)y100; p[lo + 2 * b0] = (uint)y010; p[lo + 3 * b0] = (uint)y110;
                        p[lo + 4 * b0] = (uint)y001; p[lo + 5 * b0] = (uint)y101; p[lo + 6 * b0] = (uint)y011; p[lo + 7 * b0] = (uint)y111;
                    }
                }
            }
            fixed (uint* v = V)
            {
                for (int j = 0; j < (half >> 1); j++)
                {
                    uint* p = w0 + 4L * j;      // p[r0 + 2*m0]
                    ulong t0 = (ulong)p[0] + p[2], t1 = (ulong)p[1] + p[3];
                    v[2 * j] = (uint)t0;
                    v[2 * j + 1] = (uint)(((ONE - pa) * t0 + pa * t1) >> SH);
                }
            }
        }
    }

    // One step of the chain on Z, even parity: site i has parents i and i+1.
    static unsafe void ChainLevel(uint[] V, uint[] X)
    {
        int size = 1 << N;
        for (int j = 0; j < size; j++) { X[2 * j] = V[j]; X[2 * j + 1] = V[j]; }  // bit 0 = A_0, bits 1.. = A'
        ulong[] pr = new ulong[] { 0, chP, chP, chQ };
        fixed (uint* x = X)
        {
            for (int i = 0; i < N; i++)
            {
                int step = 1 << (i + 1);         // position of A'_i, becomes A_{i+1}
                long nhigh = 1L << (N - i - 1);
                int half = 1 << i;              // bits below A_i
                for (long hi = 0; hi < nhigh; hi++)
                {
                    uint* p = x + (hi << (i + 2));
                    for (int ai = 0; ai < 2; ai++)
                    {
                        ulong f0 = pr[ai], f1 = pr[ai + 2];
                        uint* q = p + ai * half;
                        for (int lo = 0; lo < half; lo++)
                        {
                            ulong x0 = q[lo], x1 = q[lo + step];
                            q[lo] = (uint)(((ONE - f0) * x0 + f0 * x1) >> SH);
                            if (i < N - 1) q[lo + step] = (uint)(((ONE - f1) * x0 + f1 * x1) >> SH);
                        }
                    }
                }
            }
        }
        Array.Copy(X, 0, V, 0, size);            // A_N = 0
    }

    static void Reverse(uint[] V)
    {
        int size = 1 << N;
        int j = 0;
        for (int i = 0; i < size; i++)
        {
            if (i < j) { uint t = V[i]; V[i] = V[j]; V[j] = t; }
            int bit = size >> 1;
            while ((j & bit) != 0) { j ^= bit; bit >>= 1; }
            j |= bit;
        }
    }

    // w local places, bit 0 = the place farthest from the centre
    static bool[] Family()
    {
        var f = new bool[1 << w];
        int near = ((1 << s) - 1) << (w - s);
        for (int m = 0; m < (1 << w); m++)
        {
            if ((m & near) == 0) continue;
            int c = Count(m);
            if (c >= K2) { f[m] = true; continue; }
            if (c < K) continue;
            int lo = 0; while ((m >> lo & 1) == 0) lo++;
            int hi = w - 1; while ((m >> hi & 1) == 0) hi--;
            f[m] = hi - lo >= G;
        }
        for (int m = 0; m < (1 << w); m++)                       // the class must be up-closed
            for (int j = 0; j < w; j++)
                if (f[m] && !f[m | (1 << j)]) throw new Exception("class is not increasing");
        return f;
    }

    static int Mirror(int m)
    {
        int r = 0;
        for (int j = 0; j < w; j++) r |= (m >> j & 1) << (w - 1 - j);
        return r;
    }

    static int Count(int x) { int c = 0; while (x != 0) { x &= x - 1; c++; } return c; }

    static int Main(string[] args)
    {
        System.Diagnostics.Process.GetCurrentProcess().PriorityClass = System.Diagnostics.ProcessPriorityClass.BelowNormal;
        string mode = args[0];
        ulong p1 = ulong.Parse(args[1]), p2 = ulong.Parse(args[2]);
        N = int.Parse(args[3]); T = int.Parse(args[4]); w = int.Parse(args[5]); s = int.Parse(args[6]);
        K = int.Parse(args[7]); G = int.Parse(args[8]); K2 = int.Parse(args[9]);
        string dump = args.Length > 11 && args[10] == "dump" ? args[11] : null;
        int D = N / 2;
        int off = 0;                                  // "e=X": input windows start X places off the centre
        for (int i = 10; i < args.Length; i++)
            if (args[i].StartsWith("e=")) off = int.Parse(args[i].Substring(2));
        if ((N & 1) != 0 || (T & 1) != 0 || off < 0 || w + off > D || s > w || N > 27) { Console.WriteLine("bad parameters"); return 1; }
        bool lattice = mode == "lattice";
        if (lattice)
        {
            if (p1 > 32768 || p2 > 32768) return 1;
            pa = p1 << 15; pc = p1 * p2;          // a = p1/2^15, a*b = p1*p2/2^30, both exact
        }
        else
        {
            chP = p1; chQ = p2;
            if (chP > chQ || chQ > ONE) return 1;
        }

        // input windows: left = D-w .. D-1, right = D .. D+w-1 (mirrored)
        int lFirst = D - w - off, rFirst = D + off;
        // optional arguments after the first ten:  fam=FILE theta=X   class = { m : value(m) >= X } from FILE
        //                                          gout=FILE          write value(m) = min of the two sides
        //                                          dump FILE          write V_0
        string famFile = null, gout = null; uint theta = 0;
        for (int i = 10; i < args.Length; i++)
        {
            if (args[i].StartsWith("fam=")) famFile = args[i].Substring(4);
            if (args[i].StartsWith("theta=")) theta = (uint)(double.Parse(args[i].Substring(6), System.Globalization.CultureInfo.InvariantCulture) * ONE);
            if (args[i].StartsWith("gout=")) gout = args[i].Substring(5);
        }
        bool[] F;
        if (famFile == null) F = Family();
        else
        {
            var g = File.ReadAllLines(famFile);
            if (g.Length != 1 << w) throw new Exception("class file has the wrong length");
            F = new bool[1 << w];
            for (int m = 0; m < (1 << w); m++) F[m] = uint.Parse(g[m]) >= theta;
            if (F[0]) throw new Exception("empty set in class");
            for (int m = 0; m < (1 << w); m++)
                for (int j = 0; j < w; j++)
                    if (F[m] && !F[m | (1 << j)]) throw new Exception("class is not increasing");
        }
        var L = new List<int>();
        var R = new List<int>();
        for (int m = 0; m < (1 << w); m++)
            if (F[m]) { L.Add(m << lFirst); R.Add(Mirror(m) << rFirst); }

        // final condition: left-type set for child +D (places N-w..N-1), right-type for child -D (places 0..w-1)
        int size = 1 << N;
        var V = new uint[size];
        var W = new uint[2 * size];
        int mask = (1 << w) - 1;
        for (int A = 0; A < size; A++)
            V[A] = (F[(A >> (lFirst + D)) & mask] && F[Mirror((A >> off) & mask)]) ? (uint)ONE : 0u;

        var sw = System.Diagnostics.Stopwatch.StartNew();
        for (int t = 0; t < T; t++)
        {
            Reverse(V);
            if (lattice) LatticeLevel(V, W); else ChainLevel(V, W);
            if (t % 20 == 19 && sw.Elapsed.TotalSeconds > 30) { Console.Error.WriteLine("level " + (t + 1) + " " + (int)sw.Elapsed.TotalSeconds + "s"); }
        }

        uint a1L = uint.MaxValue, a1R = uint.MaxValue, a2 = uint.MaxValue;
        foreach (int I in L) a1L = Math.Min(a1L, V[I]);
        foreach (int J in R) a1R = Math.Min(a1R, V[J]);
        foreach (int I in L) foreach (int J in R) a2 = Math.Min(a2, V[I | J]);
        Console.WriteLine(string.Join(" ", mode, p1, p2, "N=" + N, "T=" + T, "w=" + w, "s=" + s, "K=" + K, "G=" + G, "K2=" + K2, "members=" + L.Count));
        Console.WriteLine("alpha1L " + a1L + " alpha1R " + a1R + " alpha2 " + a2 + "  (units 2^-30)");
        Console.WriteLine(string.Format(System.Globalization.CultureInfo.InvariantCulture,
            "alpha1L {0:F7} alpha1R {1:F7} alpha2 {2:F7} seconds {3:F1}",
            a1L / (double)ONE, a1R / (double)ONE, a2 / (double)ONE, sw.Elapsed.TotalSeconds));
        if (gout != null)
        {
            using (var f = new StreamWriter(gout))
                for (int m = 0; m < (1 << w); m++) f.WriteLine(Math.Min(V[m << lFirst], V[Mirror(m) << rFirst]));
        }
        if (dump != null)
        {
            using (var f = new StreamWriter(dump))
                for (int A = 0; A < size; A++) f.WriteLine(V[A]);
        }
        return 0;
    }
}
