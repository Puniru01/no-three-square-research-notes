using System;
using System.Collections.Generic;

public static class CheckDirections
{
    // Input is the sorted full set reconstructed from the certificate.
    // A repeated unoriented direction at a point is exactly a collinear triple.
    public static void Main()
    {
        var header = Console.ReadLine().Split(' ');
        int n = int.Parse(header[0]), count = int.Parse(header[1]);
        int[] xs = new int[count], ys = new int[count];
        for (int i = 0; i < count; i++)
        {
            var point = Console.ReadLine().Split(' ');
            xs[i] = int.Parse(point[0]);
            ys[i] = int.Parse(point[1]);
        }
        var seen = new HashSet<long>();
        long pairs = 0;
        for (int i = 0; i < count; i++)
        {
            seen.Clear();
            for (int j = i+1; j < count; j++)
            {
                int dx = xs[j]-xs[i], dy = ys[j]-ys[i];
                if (dx < 0 || (dx == 0 && dy <= 0))
                    throw new Exception("Expected distinct lexicographically sorted points.");
                int u = dx, v = Math.Abs(dy);
                while (v > 0)
                {
                    int remainder = u % v;
                    u = v;
                    v = remainder;
                }
                long code = (long)(dx/u)*(2L*n+1)+(dy/u);
                if (!seen.Add(code))
                    throw new Exception("Collinear triple, base index "+i+", end index "+j+".");
                pairs++;
            }
        }
        Console.WriteLine(pairs);
    }
}
