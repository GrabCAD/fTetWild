# Boost.Multiprecision subset

These are unmodified headers from Boost.Multiprecision and Boost.Config
1.82.0, used in `BOOST_MP_STANDALONE` mode. Boost.Config is retained in full
to support its platform-dependent includes. The Multiprecision headers are
the transitive local includes of `boost/multiprecision/cpp_int.hpp`.
They are distributed under the Boost Software License in `LICENSE_1_0.txt`.

When updating, extract the transitive includes again, preserve platform and
compiler-specific headers, and verify C++11 and all supported configurations.
