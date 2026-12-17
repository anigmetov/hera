/*

Copyright (c) 2015, M. Kerber, D. Morozov, A. Nigmetov
All rights reserved.

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.


You are under no obligation whatsoever to provide any bug fixes, patches, or
upgrades to the features, functionality or performance of the source code
(Enhancements) to anyone; however, if you choose to make your Enhancements
available either publicly, or directly to copyright holder,
without imposing a separate written license agreement for such Enhancements,
then you hereby grant the following license: a  non-exclusive, royalty-free
perpetual license to install, use, modify, prepare derivative works, incorporate
into other computer software, distribute, and sublicense such enhancements or
derivative works thereof, in binary and source code form.

  */

#ifndef HERA_WASSERSTEIN_H
#define HERA_WASSERSTEIN_H

#include <algorithm>
#include <type_traits>
#include <utility>
#include <vector>
#include <math.h>

#include "wasserstein/def_debug_ws.h"
#include "wasserstein/basic_defs_ws.h"
#include "wasserstein/auction_params.h"
#include "wasserstein/auction_result.h"
#include "common/diagram_reader.h"
#include "wasserstein/auction_runner_gs.h"
#include "wasserstein/auction_runner_jac.h"


namespace hera
{


namespace ws
{

    // A's normal points precede B's, each paired with its projection in the other vector
    template<class Real>
    inline bool match_equal_finite_points(const std::vector<DiagramPoint<Real>>& A,
                                          const std::vector<DiagramPoint<Real>>& B,
                                          bool return_matching, AuctionResult<Real>& result)
    {
        using Point = DiagramPoint<Real>;
        const auto first_diag = std::partition_point(A.begin(), A.end(),
                [](const Point& p) { return p.is_normal(); });
        const size_t n = first_diag - A.begin();
        if (n != A.size() - n)
            return false;

        // Sort pointers, not the auction inputs. IDs only break ties between duplicates.
        std::vector<const Point*> points;
        points.reserve(A.size());
        for(size_t i = 0; i < n; ++i)
            points.push_back(&A[i]);
        for(size_t i = n; i < B.size(); ++i)
            points.push_back(&B[i]);

        auto less = [](const Point* a, const Point* b) { return *a < *b; };
        std::sort(points.begin(), points.begin() + n, less);
        std::sort(points.begin() + n, points.end(), less);

        // A powered distance can underflow to zero even for distinct coordinates
        for(size_t i = 0; i < n; ++i) {
            if (points[i]->x != points[n + i]->x or points[i]->y != points[n + i]->y)
                return false;
        }

        if (return_matching) {
            for(size_t i = 0; i < n; ++i) {
                int a = points[i]->id;
                int b = points[n + i]->id;
                result.add_to_matching(a, b);
                result.add_to_matching(-b - 1, -a - 1);
            }
        }
        return true;
    }

    // to handle points with one coordinate = infinity
    template<class T, class P, class R>
    inline void get_one_dimensional_cost(std::vector<T>& pts_A, std::vector<T>& pts_B, const P& params, R& result)
    {
        using RealType = typename std::remove_reference<decltype(std::get<0>(pts_A[0]))>::type;

        if (pts_A.size() != pts_B.size()) {
            result.cost = std::numeric_limits<RealType>::infinity();
            return;
        }

        std::sort(pts_A.begin(), pts_A.end());
        std::sort(pts_B.begin(), pts_B.end());

        for(size_t i = 0; i < pts_A.size(); ++i) {
            RealType a = std::get<0>(pts_A[i]);
            RealType b = std::get<0>(pts_B[i]);

            if (params.return_matching and params.match_inf_points) {
                int id_a = std::get<1>(pts_A[i]);
                int id_b = std::get<1>(pts_B[i]);
                result.add_to_matching(id_a, id_b);
            }

            result.cost += std::pow(std::fabs(a - b), params.wasserstein_power);
        }
    }


    template<class RealType>
    struct SplitProblemInput
    {
        std::vector<DiagramPoint<RealType>> A_1;
        std::vector<DiagramPoint<RealType>> B_1;
        std::vector<DiagramPoint<RealType>> A_2;
        std::vector<DiagramPoint<RealType>> B_2;

        std::unordered_map<size_t, size_t> A_1_indices;
        std::unordered_map<size_t, size_t> A_2_indices;
        std::unordered_map<size_t, size_t> B_1_indices;
        std::unordered_map<size_t, size_t> B_2_indices;

        RealType mid_coord { 0.0 };
        RealType strip_width { 0.0 };

        void init_vectors(size_t n)
        {

            A_1_indices.clear();
            A_2_indices.clear();
            B_1_indices.clear();
            B_2_indices.clear();

            A_1.clear();
            A_2.clear();
            B_1.clear();
            B_2.clear();

            A_1.reserve(n / 2);
            B_1.reserve(n / 2);
            A_2.reserve(n / 2);
            B_2.reserve(n / 2);
        }

        void init(const std::vector<DiagramPoint<RealType>>& A,
                  const std::vector<DiagramPoint<RealType>>& B)
        {
            using DiagramPointR = DiagramPoint<RealType>;

            init_vectors(A.size());

            RealType min_sum = std::numeric_limits<RealType>::max();
            RealType max_sum = -std::numeric_limits<RealType>::max();
            for(const auto& p_A : A) {
                RealType s = p_A[0] + p_A[1];
                if (s > max_sum)
                    max_sum = s;
                if (s < min_sum)
                    min_sum = s;
                mid_coord += s;
            }

            mid_coord /= A.size();

            strip_width = 0.25 * (max_sum - min_sum);

            auto first_diag_iter = std::upper_bound(A.begin(), A.end(), 0, [](const int& a, const DiagramPointR& p) { return a < (int)(p.is_diagonal()); });
            size_t num_normal_A_points = std::distance(A.begin(), first_diag_iter);

            // process all normal points in A,
            // projections follow normal points
            for(size_t i = 0; i < A.size(); ++i) {

                assert(i < num_normal_A_points and A.is_normal() or i >= num_normal_A_points and A.is_diagonal());
                assert(i < num_normal_A_points and B.is_diagonal() or i >= num_normal_A_points and B.is_normal());

                RealType s = i < num_normal_A_points ? A[i][0] + A[i][1] : B[i][0] + B[i][1];

                if (s < mid_coord + strip_width) {
                    // add normal point and its projection to the
                    // left half
                    A_1.push_back(A[i]);
                    B_1.push_back(B[i]);
                    A_1_indices[i] = A_1.size() - 1;
                    B_1_indices[i] = B_1.size() - 1;
                }

                if (s > mid_coord - strip_width) {
                    // to the right half
                    A_2.push_back(A[i]);
                    B_2.push_back(B[i]);
                    A_2_indices[i] = A_2.size() - 1;
                    B_2_indices[i] = B_2.size() - 1;
                }

            }
        } // end init

    };

    // CAUTION:
    // this function assumes that all coordinates are finite
    // points at infinity are processed in wasserstein_cost
    template<class RealType>
    inline AuctionResult<RealType> wasserstein_cost_vec_detailed(const std::vector<DiagramPoint<RealType>>& A,
            const std::vector<DiagramPoint<RealType>>& B,
            const AuctionParams<RealType> params)
    {
        if (params.wasserstein_power < 1.0) {
            throw std::runtime_error("Bad q in Wasserstein " + std::to_string(params.wasserstein_power));
        }
        if (params.delta < 0.0) {
            throw std::runtime_error("Bad delta in Wasserstein " + std::to_string(params.delta));
        }
        if (params.initial_epsilon < 0.0) {
            throw std::runtime_error("Bad initial epsilon in Wasserstein" + std::to_string(params.initial_epsilon));
        }
        if (params.epsilon_common_ratio < 0.0) {
            throw std::runtime_error("Bad epsilon factor in Wasserstein " + std::to_string(params.epsilon_common_ratio));
        }

        AuctionResult<RealType> result;
        if (match_equal_finite_points(A, B, params.return_matching, result))
            return result;

        // just use Gauss-Seidel
        AuctionRunnerGS<RealType> auction(A, B, params);

        auction.run_auction();
        return auction.get_result();
    }

    // CAUTION:
    // this function assumes that all coordinates are finite
    // points at infinity are processed in wasserstein_cost
    template<class RealType>
    inline RealType wasserstein_cost_vec(const std::vector<DiagramPoint<RealType>>& A,
                                  const std::vector<DiagramPoint<RealType>>& B,
                                  AuctionParams<RealType>& params)
    {
        if (params.wasserstein_power < 1.0) {
            throw std::runtime_error("Bad q in Wasserstein " + std::to_string(params.wasserstein_power));
        }
        if (params.delta < 0.0) {
            throw std::runtime_error("Bad delta in Wasserstein " + std::to_string(params.delta));
        }
        if (params.initial_epsilon < 0.0) {
            throw std::runtime_error("Bad initial epsilon in Wasserstein" + std::to_string(params.initial_epsilon));
        }
        if (params.epsilon_common_ratio < 0.0) {
            throw std::runtime_error("Bad epsilon factor in Wasserstein " + std::to_string(params.epsilon_common_ratio));
        }

        if (A.empty() and B.empty())
            return 0.0;

        RealType result;

        // just use Gauss-Seidel
        AuctionRunnerGS<RealType> auction(A, B, params);

        auction.run_auction();
        result = auction.get_wasserstein_cost();
        params.final_relative_error = auction.get_relative_error();

        if (params.return_matching) {
            for(size_t bidder_idx = 0; bidder_idx < auction.num_bidders; ++bidder_idx) {
                int bidder_id = auction.get_bidder_id(bidder_idx);
                int item_id = auction.get_bidders_item_id(bidder_idx);
                params.add_to_matching(bidder_id, item_id);
            }
        }

        return result;
    }

} // ws

template<class PairContainer>
inline AuctionResult<typename DiagramTraits<PairContainer>::RealType>
wasserstein_cost_detailed(const PairContainer& A,
        const PairContainer& B,
        const AuctionParams<typename DiagramTraits<PairContainer>::RealType >& params)
{
    using Traits = DiagramTraits<PairContainer>;
    using RealType  = typename Traits::RealType;
    using DgmPoint = hera::DiagramPoint<RealType>;
    using OneDimPoint = std::tuple<RealType, int>;

    constexpr RealType plus_inf = std::numeric_limits<RealType>::infinity();
    constexpr RealType minus_inf = -std::numeric_limits<RealType>::infinity();

    bool finite_a_empty = true;
    bool finite_b_empty = true;
    RealType total_cost_A = 0;
    RealType total_cost_B = 0;

    std::vector<DgmPoint> dgm_A, dgm_B;
    // points at infinity
    std::vector<OneDimPoint> x_plus_A, x_minus_A, y_plus_A, y_minus_A;
    std::vector<OneDimPoint> x_plus_B, x_minus_B, y_plus_B, y_minus_B;
    // points with both coordinates infinite are treated as equal
    int n_minus_inf_plus_inf_A = 0;
    int n_plus_inf_minus_inf_A = 0;
    int n_minus_inf_plus_inf_B = 0;
    int n_plus_inf_minus_inf_B = 0;

    // Plain pairs have no IDs; use original input positions for the matching
    const bool use_indices = params.return_matching and
            std::is_same<typename Traits::PointType, std::pair<RealType, RealType>>::value;
    int index = 0;
    // loop over A, add projections of A-points to corresponding positions
    // in B-vector
    for(auto&& point_A : A) {
        RealType x = Traits::get_x(point_A);
        RealType y = Traits::get_y(point_A);
        int id = use_indices ? index++ : Traits::get_id(point_A);

        // skip diagonal points, including (inf, inf), (-inf, -inf)
        if (x == y) {
            continue;
        }

        if (x == plus_inf && y == minus_inf) {
            n_plus_inf_minus_inf_A++;
        } else if (x == minus_inf && y == plus_inf) {
            n_minus_inf_plus_inf_A++;
        } else if ( x == plus_inf) {
            y_plus_A.emplace_back(y, id);
        } else if (x == minus_inf) {
            y_minus_A.emplace_back(y, id);
        } else if (y == plus_inf) {
            x_plus_A.emplace_back(x, id);
        } else if (y == minus_inf) {
            x_minus_A.emplace_back(x, id);
        } else {
            dgm_A.emplace_back(x, y,  DgmPoint::NORMAL, id);
            dgm_B.emplace_back(x, y,  DgmPoint::DIAG, -id - 1);
            finite_a_empty = false;
            total_cost_A += std::pow(dgm_A.back().persistence_lp(params.internal_p), params.wasserstein_power);
        }
    }
    // the same for B
    index = 0;
    for(auto&& point_B : B) {
        RealType x = Traits::get_x(point_B);
        RealType y = Traits::get_y(point_B);
        int id = use_indices ? index++ : Traits::get_id(point_B);

        if (x == y) {
            continue;
        }

        if (x == plus_inf && y == minus_inf) {
            n_plus_inf_minus_inf_B++;
        } else if (x == minus_inf && y == plus_inf) {
            n_minus_inf_plus_inf_B++;
        } else if (x == plus_inf) {
            y_plus_B.emplace_back(y, id);
        } else if (x == minus_inf) {
            y_minus_B.emplace_back(y, id);
        } else if (y == plus_inf) {
            x_plus_B.emplace_back(x, id);
        } else if (y == minus_inf) {
            x_minus_B.emplace_back(x, id);
        } else {
            dgm_A.emplace_back(x, y,  DgmPoint::DIAG, -id - 1);
            dgm_B.emplace_back(x, y,  DgmPoint::NORMAL, id);
            finite_b_empty = false;
            total_cost_B += std::pow(dgm_B.back().persistence_lp(params.internal_p), params.wasserstein_power);
        }
    }

    AuctionResult<RealType> infinity_result;

    if (n_plus_inf_minus_inf_A != n_plus_inf_minus_inf_B || n_minus_inf_plus_inf_A != n_minus_inf_plus_inf_B) {
        infinity_result.cost = plus_inf;
        infinity_result.distance = plus_inf;
        return infinity_result;
    } else {
        ws::get_one_dimensional_cost(x_plus_A, x_plus_B, params, infinity_result);
        ws::get_one_dimensional_cost(x_minus_A, x_minus_B, params, infinity_result);
        ws::get_one_dimensional_cost(y_plus_A, y_plus_B, params, infinity_result);
        ws::get_one_dimensional_cost(y_minus_A, y_minus_B, params, infinity_result);
    }

    if (finite_a_empty) {
        AuctionResult<RealType> b_res;
        b_res.cost = total_cost_B;
        return add_results(b_res, infinity_result, params.wasserstein_power);
    }

    if (finite_b_empty) {
        AuctionResult<RealType> a_res;
        a_res.cost = total_cost_A;
        return add_results(a_res, infinity_result, params.wasserstein_power);
    }

    if (infinity_result.cost == plus_inf) {
        return infinity_result;
    } else {
        return add_results(infinity_result, hera::ws::wasserstein_cost_vec_detailed(dgm_A, dgm_B, params), params.wasserstein_power);
    }
}


template<class PairContainer>
inline typename DiagramTraits<PairContainer>::RealType
wasserstein_cost(const PairContainer& A,
                const PairContainer& B,
                const AuctionParams< typename DiagramTraits<PairContainer>::RealType > params)
{
    return wasserstein_cost_detailed(A, B, params).cost;
}

template<class PairContainer>
inline typename DiagramTraits<PairContainer>::RealType
wasserstein_dist(const PairContainer& A,
                 const PairContainer& B,
                 const AuctionParams<typename DiagramTraits<PairContainer>::RealType> params)
{
    using Real = typename DiagramTraits<PairContainer>::RealType;
    return std::pow(hera::wasserstein_cost(A, B, params), Real(1.)/params.wasserstein_power);
}

} // end of namespace hera

#endif
