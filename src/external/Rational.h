// This file is part of TriWild, a software for generating linear/curved triangle meshes.
//
// Copyright (C) 2019 Yixin Hu <yixin.hu@nyu.edu>
// This Source Code Form is subject to the terms of the Mozilla Public License
// v. 2.0. If a copy of the MPL was not distributed with this file, You can
// obtain one at http://mozilla.org/MPL/2.0/.
//

#ifndef TRIWILD_RATIONAL_H
#define TRIWILD_RATIONAL_H

#include <boost/multiprecision/cpp_int.hpp>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <utility>

namespace triwild {
    class Rational {
    public:
        Rational() = default;
        Rational(double value) : value_(from_double(value)) {}

        void canonicalize() {}
        int get_sign() const { return value_.sign(); }

        Rational& operator=(double value) {
            value_ = from_double(value);
            return *this;
        }

        friend Rational operator-(const Rational& x) { return Rational(-x.value_); }
        friend Rational operator+(const Rational& x, const Rational& y) { return Rational(x.value_ + y.value_); }
        friend Rational operator-(const Rational& x, const Rational& y) { return Rational(x.value_ - y.value_); }
        friend Rational operator*(const Rational& x, const Rational& y) { return Rational(x.value_ * y.value_); }
        friend Rational operator/(const Rational& x, const Rational& y) { return Rational(x.value_ / y.value_); }

        friend Rational pow(const Rational& x, int p) {
            Rational result = x;
            for (int i = 1; i < std::abs(p); ++i)
                result = result * x;
            return p < 0 ? Rational(1) / result : result;
        }

        friend bool operator<(const Rational& x, const Rational& y) { return x.value_ < y.value_; }
        friend bool operator>(const Rational& x, const Rational& y) { return x.value_ > y.value_; }
        friend bool operator<=(const Rational& x, const Rational& y) { return x.value_ <= y.value_; }
        friend bool operator>=(const Rational& x, const Rational& y) { return x.value_ >= y.value_; }
        friend bool operator==(const Rational& x, const Rational& y) { return x.value_ == y.value_; }
        friend bool operator!=(const Rational& x, const Rational& y) { return x.value_ != y.value_; }

        double to_double() const {
            // Match mpq_get_d's truncation toward zero for finite results.
            double result = value_.convert_to<double>();
            if (std::isinf(result)) {
                const boost::multiprecision::cpp_int limit =
                    boost::multiprecision::cpp_int(1) << std::numeric_limits<double>::max_exponent;
                if (value_ < limit && value_ > -limit)
                    result = std::copysign(std::numeric_limits<double>::max(), result);
            } else if (result != 0) {
                const boost::multiprecision::cpp_rational converted(result);
                if ((result > 0 && converted > value_) || (result < 0 && converted < value_))
                    result = std::nextafter(result, 0.0);
            }
            return result == 0 ? 0.0 : result;
        }

        friend std::ostream& operator<<(std::ostream& os, const Rational& value) {
            return os << value.to_double();
        }

    private:
        explicit Rational(boost::multiprecision::cpp_rational value) : value_(std::move(value)) {}

        static boost::multiprecision::cpp_rational from_double(double value) {
            if (!std::isfinite(value))
                throw std::invalid_argument("Rational requires a finite value");
            return boost::multiprecision::cpp_rational(value);
        }

        boost::multiprecision::cpp_rational value_;
    };
}

#endif // TRIWILD_RATIONAL_H
