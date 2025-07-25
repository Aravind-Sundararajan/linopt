#ifndef MAPPER_H_
#define MAPPER_H_

#include "base.h"
#include "util.h"
#include "vec.h"
#include "mat.h"
#include <vector>
#include <algorithm>
#include <functional>
#include <stdexcept>

using namespace std;

class mapper {
public:
    // Static function for backward compatibility
    static int map(const std::string& Aname, const std::string& bname, const std::string& out_name) {
        mapper m;
        return m.transform(Aname, bname, out_name);
    }
    
    // Modern interface
    int transform(const std::string& Aname, const std::string& bname, const std::string& out_name) {
        try {
            mat<double> A(Aname);
            ofstream OSTRM(out_name);
            if (!OSTRM.is_open()) {
                throw std::runtime_error("Cannot open output file: " + out_name);
            }
            
            string str, line;
            double f;
            size_t sz;
            ifstream bfile(bname);
            if (!bfile.is_open()) {
                throw std::runtime_error("Cannot open input file: " + bname);
            }
            
            std::size_t Y = 0;
            vec<double> b(A.size_x);
            
            while(getline(bfile, line) && !line.empty()) {
                istringstream issline(line);
                std::size_t X = 0;
                while(getline(issline, str, ',')) {
                    f = stof(str, &sz);
                    if (abs(f) < TOL) {
                        f = 0;
                    }
                    if (X > 0) {
                        b(X-1) = f;
                    }
                    X++;
                }
                b(X-1) = 1;
                issline.clear();
                
                string sep = "";
                for (std::size_t Y = 0; Y < A.size_y; Y++) {
                    double vec = 0;
                    for (std::size_t X = 0; X < A.size_x; X++) {
                        vec += b(X) * A(Y, X);
                    }
                    OSTRM << sep << vec;
                    sep = ",";
                }
                Y++;
                OSTRM << endl;
            }
            OSTRM.close();
            return 0;
        } catch (const std::exception& e) {
            cerr << "Error in mapper::transform: " << e.what() << endl;
            return 1;
        }
    }
    
    // Vector-based transformation
    template<typename T>
    std::vector<vec<T>> transform_batch(const mat<T>& A, const std::vector<vec<T>>& b_vectors) {
        std::vector<vec<T>> results;
        results.reserve(b_vectors.size());
        
        for (const auto& b : b_vectors) {
            if (b.size() != A.size_x) {
                throw std::invalid_argument("Vector size must match matrix columns");
            }
            
            vec<T> result(A.size_y);
            for (std::size_t i = 0; i < A.size_y; ++i) {
                T sum = T{};
                for (std::size_t j = 0; j < A.size_x; ++j) {
                    sum += b(j) * A(i, j);
                }
                result(i) = sum;
            }
            results.push_back(std::move(result));
        }
        
        return results;
    }
    
    // Functional transformation
    template<typename T, typename F>
    std::vector<vec<T>> transform_with_function(const mat<T>& A, const std::vector<vec<T>>& b_vectors, F&& func) {
        auto results = transform_batch(A, b_vectors);
        std::for_each(results.begin(), results.end(), std::forward<F>(func));
        return results;
    }
};

// Free function for backward compatibility
inline int map(const std::string& Aname, const std::string& bname, const std::string& out_name) {
    return mapper::map(Aname, bname, out_name);
}

#endif
