// ---------------------------------------------------------------------
//
// Copyright (c) 2026 - 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

// Check that BalanceUtilities::binPack() assigns every box to the same processor as a scan of all processors, for
// every processor count from 1 to the number of processes and for random and tie-heavy weights. A ProcessorMapping
// holds only processor numbers below the number of processes.

#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>

#include <tbox/Array.h>

#include <BalanceUtilities.h>
#include <ProcessorMapping.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <functional>
#include <random>
#include <vector>

#include <ibtk/app_namespaces.h>

// The greedy assignment that binPack() documents: each box in turn goes to the processor whose work, with the box,
// comes closest to the average without exceeding it, or exceeds it least.
static std::vector<int>
scan(const std::vector<double>& weights, const int nproc)
{
    double avg_work = 0.0;
    for (const double w : weights) avg_work += w;
    avg_work /= nproc;
    std::vector<double> work(nproc, 0.0);
    std::vector<int> mapping(weights.size(), 0);
    for (std::size_t b = 0; b < weights.size(); ++b)
    {
        int proc = 0;
        double diff = avg_work - (work[0] + weights[b]);
        for (int p = 1; p < nproc; ++p)
        {
            const double d = avg_work - (work[p] + weights[b]);
            if ((diff > 0.0 && d >= 0.0 && d < diff) || (diff < 0.0 && d > diff))
            {
                diff = d;
                proc = p;
            }
        }
        work[proc] += weights[b];
        mapping[b] = proc;
    }
    return mapping;
}

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    std::ofstream output;
    if (IBTK_MPI::getRank() == 0) output.open("output");

    const char* const kinds[] = { "random", "small integers", "tenths", "powers of two", "equal", "patch sizes" };
    std::mt19937_64 rng(1);
    for (int nproc = 1; nproc <= IBTK_MPI::getNodes(); ++nproc)
    {
        for (int kind = 0; kind < 6; ++kind)
        {
            int cases = 0, differ = 0;
            for (int trial = 0; trial < 100; ++trial)
            {
                std::vector<double> weights(rng() % 200);
                for (double& w : weights)
                {
                    switch (kind)
                    {
                    case 0:
                        w = static_cast<double>(rng() % 1000000) / 1000.0;
                        break;
                    case 1:
                        w = static_cast<double>(rng() % 5);
                        break;
                    case 2:
                        w = static_cast<double>(1 + rng() % 3) * 0.1;
                        break;
                    case 3:
                        w = std::ldexp(1.0, static_cast<int>(rng() % 60) - 30);
                        break;
                    case 4:
                        w = 1.0;
                        break;
                    default:
                        w = 64.0 * 64.0 * static_cast<double>(1 + rng() % 4);
                        break;
                    }
                }
                if (trial % 2 == 0) std::sort(weights.begin(), weights.end(), std::greater<double>());

                tbox::Array<double> samrai_weights(static_cast<int>(weights.size()));
                for (std::size_t i = 0; i < weights.size(); ++i) samrai_weights[i] = weights[i];
                ProcessorMapping mapping;
                BalanceUtilities<NDIM>::binPack(mapping, samrai_weights, nproc);

                const std::vector<int> expected = scan(weights, nproc);
                bool same = true;
                for (std::size_t i = 0; i < weights.size(); ++i)
                    same = same && mapping.getProcessorAssignment(static_cast<int>(i)) == expected[i];
                ++cases;
                if (!same) ++differ;
            }
            output << "nproc " << nproc << ", " << kinds[kind] << " weights: " << cases << " cases, " << differ
                   << " differ from the scan\n";
        }
    }
}
