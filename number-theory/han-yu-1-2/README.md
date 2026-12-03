# Two sparse binary numbers with a product full of ones

Look at the positions of the ones after the binary point. Han Yu asked whether two numbers whose ones avoid long equally spaced patterns can multiply to a number with arbitrarily long such patterns. The paper gives a pair where each input avoids even three equally spaced ones. [Original Question 1.2](https://arxiv.org/pdf/1802.04137v2#page=1)

Start with the whole numbers whose base-four digits are all 0 or 1. The list begins $0,1,4,5,16,17,20,21$. Moser’s representation gives one way to write each whole number as an element of this list plus twice another element. This controls which powers of two occur when the two binary expansions are multiplied. [Moser’s construction](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/6/1/94480/on-the-representation-of-1-2-n-by-sums)

One omitted term leaves gaps in the product’s zero digits. The binary places numbered 6 through 9 are all ones. So are places 18 through 33, counting the first place after the binary point as 1. The same argument gives blocks of $4^m$ consecutive ones for every $m$. Infinitely many zeros remain, so the answer also works with the usual convention for binary expansions. [Paper, explicit numbers, and Lean proof](https://github.com/oakplank/erdosian-binary-products)
