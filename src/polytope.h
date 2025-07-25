#ifndef POLYTOPE_H_
#define POLYTOPE_H_

#include "base.h"
#include "util.h"
#include "vec.h"
#include "mat.h"
#include <vector>
#include <algorithm>
#include <functional>
#include <stdexcept>
#include <memory>
#include <limits>

using namespace std;

template <typename T>
class polytope {
public:
    using size_type = std::size_t;
    using value_type = T;
    
    // Constructors
    polytope() : size_x(1), size_y(1) {
        initialize_from_Ab(mat<T>(1, 1), vec<T>(1));
    }
    
    polytope(const mat<T>& Ain, const vec<T>& bin) {
        initialize_from_Ab(Ain, bin);
    }
    
    polytope(const mat<T>& Hin) {
        initialize_from_H(Hin);
    }
    
    polytope(const std::string& Afile, const std::string& bfile) {
        initialize_from_Ab(mat<T>(Afile), vec<T>(bfile));
    }
    
    polytope(const std::string& Hfile) {
        initialize_from_H(mat<T>(Hfile));
    }
    
    // Copy constructor
    polytope(const polytope& other) = default;
    
    // Move constructor
    polytope(polytope&& other) noexcept = default;
    
    // Copy assignment
    polytope& operator=(const polytope& other) = default;
    
    // Move assignment
    polytope& operator=(polytope&& other) noexcept = default;
    
    // Destructor
    ~polytope() = default;

    // Member variables
    size_type size_x, size_y;
    mat<T> A;
    vec<T> b;
    mat<T> AT;
    mat<T> matb;
    mat<T> auxilliar_points;
    vec<T> lambdas;
    mat<T> HT;
    mat<T> H;
	vec<T> hom;

    // Core functionality
    bool check_inside(const vec<T>& p) const {
        if (p.size() != size_x) {
            throw std::invalid_argument("Point dimension must match polytope dimension");
        }
        
        for (size_type Y = 0; Y < size_y; Y++) {
            vec<T> this_row = H.row(Y);
            T val = (hom.concat(p)) % this_row;
            if (val < -TOL) {
                return false;
            }
        }
        return true;
    }
    
    void find_auxilliar_points() {
        auxilliar_points.set_all(0);
        for (size_type Y = 0; Y < A.size_y; Y++) {
            size_type X = 0;
            while (X < A.size_x && abs(A(Y, X)) < TOL) {
                X++;
            }
            if (X < A.size_x) {
                auxilliar_points(Y, X) = b(Y) / A(Y, X);
            }
        }
    }
    
    void compute_lambdas(const vec<T>& point, const vec<T>& direction) {
        if (point.size() != size_x || direction.size() != size_x) {
            throw std::invalid_argument("Point and direction dimensions must match polytope dimension");
        }
        
        for (size_type Y = 0; Y < size_y; Y++) {
            T d = direction % A.row(Y);
            if (abs(d) < TOL) {
                lambdas(Y) = std::numeric_limits<T>::quiet_NaN();
            } else {
                T n = (auxilliar_points.row(Y) - point) % A.row(Y);
                lambdas(Y) = n / d;
            }
        }
    }

    // Modern interface methods
    bool contains(const vec<T>& point) const {
        return check_inside(point);
    }
    
    bool contains(const std::vector<T>& point) const {
        vec<T> v_point(point.size());
        for (size_type i = 0; i < point.size(); ++i) {
            v_point(i) = point[i];
        }
        return check_inside(v_point);
    }
    
    vec<T> project(const vec<T>& point) const {
        // Simple projection: find closest point on boundary
        // This is a simplified implementation
        if (check_inside(point)) {
            return point;
        }
        
        vec<T> projected = point;
        for (size_type i = 0; i < size_y; ++i) {
            vec<T> normal = A.row(i);
            T distance = (normal % point - b(i)) / (normal % normal);
            if (distance > 0) {
                projected = projected - normal * distance;
            }
        }
        return projected;
    }
    
    T distance_to_boundary(const vec<T>& point) const {
        if (check_inside(point)) {
            return T{};
        }
        
        T min_distance = std::numeric_limits<T>::max();
        for (size_type i = 0; i < size_y; ++i) {
            vec<T> normal = A.row(i);
            T distance = abs(normal % point - b(i)) / sqrt(normal % normal);
            min_distance = std::min(min_distance, distance);
        }
        return min_distance;
    }
    
    std::vector<vec<T>> get_vertices() const {
        // This would require vertex enumeration
        // For now, return empty vector
        return {};
    }
    
    std::vector<vec<T>> get_facets() const {
        std::vector<vec<T>> facets;
        facets.reserve(size_y);
        for (size_type i = 0; i < size_y; ++i) {
            facets.push_back(A.row(i));
        }
        return facets;
    }

    // Printing methods
    void print_A() const {
        cout << "A:[" << A.size_y << "," << A.size_x << "]" << endl;
        A.print();
    }
    
    void print_b() const {
        cout << "b:[" << b.size() << "]" << endl;
        b.print();
    }
    
    void print_aux() const {
        cout << "Aux:[" << auxilliar_points.size_y << "," << auxilliar_points.size_x << "]" << endl;
        auxilliar_points.print();
    }
    
    void print_lambdas() const {
        cout << "lam:[" << lambdas.size() << "]" << endl;
        lambdas.print();
    }
    
    void print_H() const {
        cout << "H:[" << H.size_y << "," << H.size_x << "]" << endl;
        H.print();
    }
    
    void dump() const {
        cout << "dumping polytope:" << endl;
        print_H();
        print_A();
        print_b();
        print_aux();
        print_lambdas();
    }

private:
    void initialize_from_Ab(const mat<T>& Ain, const vec<T>& bin) {
		A = Ain;
		b = bin;
		AT = A.transpose();
		matb = to_mat(b);
		HT = matb.concat(-AT);
		H = HT.transpose();
		size_x = A.size_x;
		size_y = A.size_y;
        auxilliar_points = mat<T>(size_y, size_x);
		lambdas = vec<T>(size_y);
        hom = vec<T>(1);
        hom(0) = 1;
    }
    
    void initialize_from_H(const mat<T>& Hin) {
		H = Hin;
		HT = H.transpose();
		b = H.col(0);
        A = -H.trunc(0, 1, H.size_y, H.size_x - 1);
		matb = to_mat(b);
		size_x = A.size_x;
		size_y = A.size_y;
        auxilliar_points = mat<T>(size_y, size_x);
		lambdas = vec<T>(size_y);
        hom = vec<T>(1);
        hom(0) = 1;
    }
};

// Utility functions
template<typename T>
polytope<T> intersection(const polytope<T>& p1, const polytope<T>& p2) {
    // Combine constraints from both polytopes
    mat<T> combined_A = p1.A.concat(p2.A);
    vec<T> combined_b = p1.b.concat(p2.b);
    return polytope<T>(combined_A, combined_b);
}

template<typename T>
polytope<T> minkowski_sum(const polytope<T>& p1, const polytope<T>& p2) {
    // Minkowski sum implementation would go here
    // This is a placeholder
    return p1;
}

template<typename T>
bool is_empty(const polytope<T>& p) {
    // Check if polytope is empty by solving a feasibility problem
    // This is a simplified check
    return p.size_y == 0;
}

template<typename T>
T volume(const polytope<T>& p) {
    // Volume computation would require vertex enumeration
    // This is a placeholder
    return T{};
}

#endif
