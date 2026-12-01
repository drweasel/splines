#pragma once
/* This file is part of the Spline Approximation Library.
 *
 * Copyright (C) 2018 Michael Weitzel <mich@elweitzel.de>
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at <http://mozilla.org/MPL/2.0/>.
 */
#include "Lerp.h"
#include <cstddef>
#include <cmath>
#include <algorithm>

class LinearPartition : private Lerp< double >
{
public:
    struct Interval
    {
        const int index;
        const int low;
        const int high;
        int pos;

        Interval()
          : index(-1)
          , low(0)
          , high(0)
          , pos(-1)
        {
        }
        Interval(int index, int low, int high)
          : index(index)
          , low(low)
          , high(high)
          , pos(-1)
        {
        }
        std::size_t size() const { return high - low + 1; }
        int operator*() const { return pos; }
        Interval& operator++()
        {
            ++pos;
            return *this;
        }
        Interval begin() const
        {
            Interval b(*this);
            b.pos = low;
            return b;
        }
        Interval end() const
        {
            Interval e(*this);
            e.pos = high + 1;
            return e;
        }
        bool operator!=(const Interval& r) const { return pos != r.pos; }
    };

    LinearPartition() = default;

    LinearPartition(std::size_t dim, std::size_t n)
      : Lerp< double >(
          0,
          dim > 0 ? int(dim) : 1,
          std::min(int(n + 1), (dim > 0 ? int(dim) - 1 : 0) + 2))
    {
        if (dim == 0 || n == 0)
            Lerp< double >();
    }

    LinearPartition(int low, int high, std::size_t n)
      : Lerp< double >(
          low,
          low <= high ? high + 1 : low + 1,
          std::min(int(n + 1), (low <= high ? high : low) - low + 2))
    {
        if (high == low || n == 0)
            Lerp< double >();
    }

    Interval operator[](int b) const
    {
        return Interval(
          b,
          int(std::floor(Lerp< double >::operator[](b) + .5)),
          int(std::floor(Lerp< double >::operator[](b + 1) + .5)) - 1);
    }

    Interval operator*() const { return operator[](Step()); }
    Interval operator->() const { return operator*(); }
    LinearPartition& operator++()
    {
        Lerp< double >::operator++();
        return *this;
    }
    LinearPartition& operator--()
    {
        Lerp< double >::operator--();
        return *this;
    }

    using Lerp< double >::operator bool;

    LinearPartition begin() const
    {
        LinearPartition rp;
        static_cast< Lerp< double >& >(rp) = Lerp< double >::begin();
        return rp;
    }

    LinearPartition end() const
    {
        LinearPartition rp;
        static_cast< Lerp< double >& >(rp) = Lerp< double >::end();
        if (rp.Step() > 0)
            --rp;
        return rp;
    }

    bool operator==(const LinearPartition& r) const
    {
        return Lerp< double >::operator==(r);
    }
    bool operator!=(const LinearPartition& r) const
    {
        return Lerp< double >::operator!=(r);
    }

    std::size_t Size() const
    {
        return Lerp< double >::Size() > 0 ? Lerp< double >::Size() - 1 : 0;
    }

    using Lerp< double >::Step;
};

// vim: fenc=utf-8 et:
