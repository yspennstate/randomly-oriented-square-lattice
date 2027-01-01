// Monte Carlo of one block, written from the definitions in Z^2 coordinates, independently of block.cs.
// Usage: simulate A B T s K TRIALS   (arc probabilities A/32768 and B/32768, block height T)
using System;
class Simulate
{
    const ulong SEED0 = 0x9E3779B97F4A7C15UL, SEED1 = 0xBF58476D1CE4E5B9UL;
    static ulong s0, s1;
    static ulong Next() { ulong x = s0, y = s1; s0 = y; x ^= x << 23; s1 = x ^ y ^ (x >> 17) ^ (y >> 26); return s1 + y; }
    static int Mask(uint thr, int n)
    {
        int m = 0; ulong r = 0;
        for (int j = 0; j < n; j++) { if (j % 4 == 0) r = Next(); if ((uint)(r & 32767) < thr) m |= 1 << j; r >>= 16; }
        return m;
    }
    static int Count(int x) { int c = 0; while (x != 0) { x &= x - 1; c++; } return c; }
    static void Main(string[] args)
    {
        uint A = uint.Parse(args[0]), B = uint.Parse(args[1]);
        int N = 26, D = 13, full = (1 << N) - 1;
        int T = int.Parse(args[2]), s = int.Parse(args[3]), K = int.Parse(args[4]), trials = int.Parse(args[5]);
        // on each side the K farthest places that still contain a near one, then the union of the two
        var left = new int[K]; var right = new int[K];
        left[0] = -12; for (int i = 1; i < K; i++) left[i] = -s - 1 + i;
        right[K - 1] = 11; for (int i = 0; i < K - 1; i++) right[i] = s - K + 1 + i;
        var both = new int[2 * K]; left.CopyTo(both, 0); right.CopyTo(both, K);
        int[][] inputs = { left, right, both };
        foreach (var inp in inputs)
        {
            int hit = 0; s0 = SEED0; s1 = SEED1;
            for (int k = 0; k < trials; k++)
            {
                int L = 0; foreach (int x in inp) L |= 1 << (x + D);        // o_0 = -D
                for (int t = 0; t < T && L != 0; t++)
                {
                    int o = (t + 1) / 2 - D, o1 = (t + 2) / 2 - D, d = o1 - o;  // window starts at levels t, t+1
                    // bit j: the edges leaving the lower vertex with label o+j (horizontal and vertical)
                    int hf = Mask(A, N), hb = Mask(B, N), vf = Mask(A, N), vb = Mask(B, N);
                    int U = 0;
                    while (true)
                    {
                        // bit i of U is the upper vertex with label o1+i, bit j of L the lower vertex with label o+j
                        int fromH = L & hf;  // lands on label o+j+1
                        int fromV = L & vf;  // lands on label o+j
                        int U2 = U | ((d == 1 ? fromH : (fromH << 1)) & full) | ((d == 1 ? (fromV >> 1) : fromV) & full);
                        // reversed arcs: upper label o+j+1 to lower j (horizontal), upper o+j to lower j (vertical)
                        int upH = d == 1 ? U2 : (U2 >> 1);
                        int upV = d == 1 ? ((U2 << 1) & full) : U2;
                        int L2 = L | (upH & hb) | (upV & vb);
                        if (U2 == U && L2 == L) break;
                        U = U2; L = L2;
                    }
                    L = U;
                }
                // top level: o_T = T/2 - D.  The child (1,1) takes bits 14..25, the child (1,-1) bits 0..11.
                int r1 = (L >> 14) & 0xFFF;  // bit i: x = i-12
                int l1 = L & 0xFFF;          // bit i: x = i
                bool okR = Count(r1) >= K && (r1 >> (12 - s)) != 0;          // some x >= -s
                bool okL = Count(l1) >= K && (l1 & ((1 << s) - 1)) != 0;     // some x <= s-1
                if (okR && okL) hit++;
            }
            double p = (double)hit / trials;
            Console.WriteLine(A + " " + B + " T=" + T + " s=" + s + " K=" + K + " input {" + string.Join(",", inp) + "}  "
                + p.ToString("F5") + "  s.e. " + Math.Sqrt(p * (1 - p) / trials).ToString("F5") + "  trials " + trials);
        }
    }
}
