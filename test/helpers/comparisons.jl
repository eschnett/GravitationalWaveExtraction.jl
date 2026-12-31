# What more than one test file compares fields with.

"The largest modulus in an array."
largest(f) = maximum(abs, f)

"Whether two arrays are the same to the bit, the signs of zeros among them."
same_bits(a, b) =
    size(a) == size(b) && reinterpret(UInt64, vec(a)) == reinterpret(UInt64, vec(b))
