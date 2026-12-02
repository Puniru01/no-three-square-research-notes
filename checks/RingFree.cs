using System;
using System.Collections.Generic;

// Read one real board at a time and mark every point on an old integer secant.
// Input: n count, followed by count lines x y. Output: left representatives only.
public static class RingFree
{
    private static int Gcd(int a, int b)
    {
        a = Math.Abs(a);
        b = Math.Abs(b);
        while (b != 0)
        {
            int next = a % b;
            a = b;
            b = next;
        }
        return a;
    }

    private static int Steps(int coordinate, int step, int n)
    {
        if (step == 0) return int.MaxValue;
        return step > 0 ? (n - 1 - coordinate) / step : coordinate / -step;
    }

    public static void Main()
    {
        string input;
        while ((input = Console.ReadLine()) != null)
        {
            string[] header = input.Split(' ');
            int n = int.Parse(header[0]);
            int count = int.Parse(header[1]);
            int[] xs = new int[count];
            int[] ys = new int[count];
            bool[] occupied = new bool[checked(n * n)];
            for (int i = 0; i < count; i++)
            {
                string[] point = Console.ReadLine().Split(' ');
                xs[i] = int.Parse(point[0]);
                ys[i] = int.Parse(point[1]);
                occupied[n * xs[i] + ys[i]] = true;
            }
            for (int i = 0; i < count; i++)
            {
                for (int j = i + 1; j < count; j++)
                {
                    int dx = xs[j] - xs[i], dy = ys[j] - ys[i];
                    int scale = Gcd(dx, dy);
                    dx /= scale;
                    dy /= scale;
                    int back = Math.Min(Steps(xs[i], -dx, n), Steps(ys[i], -dy, n));
                    int forward = Math.Min(Steps(xs[i], dx, n), Steps(ys[i], dy, n));
                    int stride = n * dx + dy;
                    int cell = n * xs[i] + ys[i] - back * stride;
                    for (int t = -back; t <= forward; t++, cell += stride)
                        occupied[cell] = true;
                }
            }
            var free = new List<int>();
            for (int x = 0; x < n / 2; x++)
                for (int y = 0; y < n; y++)
                    if (!occupied[n * x + y]) free.Add(n * x + y);
            Console.WriteLine(string.Join(" ", free));
        }
    }
}
