#ifndef VEC_H_
#define VEC_H_

#include <vector>
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <numeric>
#include <functional>
#include <stdexcept>
#include <type_traits>
#include "base.h"
#include "util.h"

using namespace std;

template <typename T>
class vec : public std::vector<T> {
public:
    using base_type = std::vector<T>;
    using value_type = T;
    using size_type = typename base_type::size_type;
    using reference = typename base_type::reference;
    using const_reference = typename base_type::const_reference;
    using iterator = typename base_type::iterator;
    using const_iterator = typename base_type::const_iterator;

    // Constructors
    vec() : base_type(1, T{}) {}
    
    explicit vec(size_type size) : base_type(size, T{}) {}
    
    vec(size_type size, const T& value) : base_type(size, value) {}
    
    template<typename InputIt>
    vec(InputIt first, InputIt last) : base_type(first, last) {}
    
    vec(std::initializer_list<T> init) : base_type(init) {}
    
    // Templated copy constructor for casting between different types
    template <typename U>
    vec(const vec<U>& v) : base_type(v.size()) {
        for (size_type i = 0; i < v.size(); ++i) {
            (*this)[i] = static_cast<T>(v[i]);
        }
    }
    
    // File constructor
    explicit vec(const std::string& Aname) : base_type() {
		size_type size = nElem(Aname);
        this->resize(size);
		set_all(Aname);
    }
    
    // Copy constructor
    vec(const vec& other) = default;
    
    // Move constructor
    vec(vec&& other) noexcept = default;
    
    // Copy assignment
    vec& operator=(const vec& other) = default;
    
    // Templated assignment operator for cross-type assignment
    template <typename U>
    vec& operator=(const vec<U>& other) {
        this->resize(other.size());
        for (size_type i = 0; i < other.size(); ++i) {
            (*this)[i] = static_cast<T>(other[i]);
        }
        return *this;
    }
    
    // Move assignment
    vec& operator=(vec&& other) noexcept = default;
    
    // Destructor
    ~vec() = default;

    // Element access with bounds checking
    reference at(size_type index) {
        return base_type::at(index);
    }
    
    const_reference at(size_type index) const {
        return base_type::at(index);
    }
    
    // Operator access (no bounds checking for performance)
    reference operator()(size_type index) {
        return (*this)[index];
    }
    
    const_reference operator()(size_type index) const {
        return (*this)[index];
    }
    
    // Setter with bounds checking
    void set(size_type index, const T& value) {
        if (index >= this->size()) {
            throw std::out_of_range("Index out of range");
        }
        (*this)[index] = value;
    }
    
    // Set all elements to a value
    void set_all(const T& value) {
        std::fill(this->begin(), this->end(), value);
    }
    
    // Copy from another vector
    void set_all(const vec& other) {
        size_type min_size = std::min(this->size(), other.size());
        for (size_type i = 0; i < min_size; ++i) {
            (*this)[i] = other[i];
        }
    }
    
    // Set values from file
    void set_all(const std::string& Aname) {
        string line, str;
		T f;
		ifstream Afile(Aname);
		size_t X = 0;
        while(getline(Afile, line) && !line.empty()) {
			istringstream issline(line);
            while(getline(issline, str, ',')) {
				istringstream ss(str);
				ss >> f;
                if (X < this->size()) {
                    (*this)[X] = f;
                }
				X++;
				ss.clear();
			}
			issline.clear();
		}
		Afile.close();
    }

    // Mathematical operations
    vec operator+() const {
        return *this;
    }
    
    vec operator-() const {
        vec result(*this);
        std::transform(result.begin(), result.end(), result.begin(), 
                      std::negate<T>());
        return result;
    }
    
    vec operator+(const T& scalar) const {
        vec result(*this);
        std::transform(result.begin(), result.end(), result.begin(),
                      [&scalar](const T& x) { return x + scalar; });
        return result;
    }
    
    vec operator-(const T& scalar) const {
        vec result(*this);
        std::transform(result.begin(), result.end(), result.begin(),
                      [&scalar](const T& x) { return x - scalar; });
        return result;
    }
    
    vec operator*(const T& scalar) const {
        vec result(*this);
        std::transform(result.begin(), result.end(), result.begin(),
                      [&scalar](const T& x) { return x * scalar; });
        return result;
    }
    
    vec operator/(const T& scalar) const {
        if (scalar == T{}) {
            throw std::invalid_argument("Division by zero");
        }
        vec result(*this);
        std::transform(result.begin(), result.end(), result.begin(),
                      [&scalar](const T& x) { return x / scalar; });
        return result;
    }
    
    vec operator+(const vec& other) const {
        if (this->size() != other.size()) {
            throw std::invalid_argument("Vector sizes must match");
        }
        vec result(*this);
        std::transform(result.begin(), result.end(), other.begin(), result.begin(),
                      std::plus<T>());
        return result;
    }
    
    vec operator-(const vec& other) const {
        if (this->size() != other.size()) {
            throw std::invalid_argument("Vector sizes must match");
        }
        vec result(*this);
        std::transform(result.begin(), result.end(), other.begin(), result.begin(),
                      std::minus<T>());
        return result;
    }
    
    vec operator*(const vec& other) const {
        if (this->size() != other.size()) {
            throw std::invalid_argument("Vector sizes must match");
        }
        vec result(*this);
        std::transform(result.begin(), result.end(), other.begin(), result.begin(),
                      std::multiplies<T>());
        return result;
    }
    
    vec operator/(const vec& other) const {
        if (this->size() != other.size()) {
            throw std::invalid_argument("Vector sizes must match");
        }
        vec result(*this);
        std::transform(result.begin(), result.end(), other.begin(), result.begin(),
                      std::divides<T>());
        return result;
    }
    
    // Dot product
    T operator%(const vec& other) const {
        if (this->size() != other.size()) {
            throw std::invalid_argument("Vector sizes must match");
        }
        return std::inner_product(this->begin(), this->end(), other.begin(), T{});
    }

    // Assignment operators
    vec& operator+=(const T& scalar) {
        std::transform(this->begin(), this->end(), this->begin(),
                      [&scalar](const T& x) { return x + scalar; });
		return *this;
		}
    
    vec& operator-=(const T& scalar) {
        std::transform(this->begin(), this->end(), this->begin(),
                      [&scalar](const T& x) { return x - scalar; });
		return *this;
		}
    
    vec& operator*=(const T& scalar) {
        std::transform(this->begin(), this->end(), this->begin(),
                      [&scalar](const T& x) { return x * scalar; });
		return *this;
    }
    
    vec& operator/=(const T& scalar) {
        if (scalar == T{}) {
            throw std::invalid_argument("Division by zero");
        }
        std::transform(this->begin(), this->end(), this->begin(),
                      [&scalar](const T& x) { return x / scalar; });
		return *this;
    }
    
    vec& operator+=(const vec& other) {
        if (this->size() != other.size()) {
            throw std::invalid_argument("Vector sizes must match");
        }
        std::transform(this->begin(), this->end(), other.begin(), this->begin(),
                      std::plus<T>());
		return *this;
    }
    
    vec& operator-=(const vec& other) {
        if (this->size() != other.size()) {
            throw std::invalid_argument("Vector sizes must match");
        }
        std::transform(this->begin(), this->end(), other.begin(), this->begin(),
                      std::minus<T>());
		return *this;
    }
    
    vec& operator*=(const vec& other) {
        if (this->size() != other.size()) {
            throw std::invalid_argument("Vector sizes must match");
        }
        std::transform(this->begin(), this->end(), other.begin(), this->begin(),
                      std::multiplies<T>());
		return *this;
    }
    
    vec& operator/=(const vec& other) {
        if (this->size() != other.size()) {
            throw std::invalid_argument("Vector sizes must match");
        }
        std::transform(this->begin(), this->end(), other.begin(), this->begin(),
                      std::divides<T>());
		return *this;
    }

    // Mathematical functions
    T sum() const {
        return std::accumulate(this->begin(), this->end(), T{});
    }
    
    T product() const {
        return std::accumulate(this->begin(), this->end(), T{1}, std::multiplies<T>());
    }
    
    T min() const {
        if (this->empty()) {
            throw std::runtime_error("Cannot find minimum of empty vector");
        }
        return *std::min_element(this->begin(), this->end());
    }
    
    T max() const {
        if (this->empty()) {
            throw std::runtime_error("Cannot find maximum of empty vector");
        }
        return *std::max_element(this->begin(), this->end());
    }
    
    // Function application
    template<typename F>
    vec apply(F&& func) const {
        vec result(*this);
        std::transform(result.begin(), result.end(), result.begin(), std::forward<F>(func));
        return result;
    }
    
    // Legacy compatibility
    vec fun(T (*func)(T)) const {
        return apply(func);
    }

    // Vector operations
    vec append(const T& value) const {
        vec result(*this);
        result.push_back(value);
        return result;
    }
    
    vec concat(const vec& other) const {
        vec result(*this);
        result.insert(result.end(), other.begin(), other.end());
        return result;
    }
    
    vec trunc(size_type start, size_type length) const {
        if (start >= this->size()) {
            throw std::out_of_range("Start index out of range");
        }
        size_type end = std::min(start + length, this->size());
        return vec(this->begin() + start, this->begin() + end);
    }
    
    vec cutrow(size_type index) const {
        if (index >= this->size()) {
            throw std::out_of_range("Index out of range");
        }
        vec result;
        result.reserve(this->size() - 1);
        for (size_type i = 0; i < this->size(); ++i) {
            if (i != index) {
                result.push_back((*this)[i]);
            }
        }
        return result;
    }

    // Printing
    void print() const {
        for (const auto& value : *this) {
            cout << setprecision(3) << setfill(' ') << setw(7) << value << " ";
	}
	cout << endl;
    }
    
    void print(const std::string& Aname) const {
	std::size_t X;
	ofstream OSTRM(Aname);
	if (!OSTRM.is_open()) {
		cerr << "Output file isn't open" << endl;
		exit(1);
	}
	string sep = "";
        for (X = 0; X < this->size(); X++) {
            OSTRM << sep << (*this)[X];
		sep = ",";
	}
	OSTRM << endl;
	OSTRM.close();
    }
    
    void print(const std::string& Aname, const std::size_t precision) const {
	std::size_t X;
	ofstream OSTRM(Aname);
	OSTRM.precision(dbl::max_digits10);
	OSTRM.setf(ios::fixed);
	if (!OSTRM.is_open()) {
		cerr << "Output file isn't open" << endl;
		exit(1);
	}
	string sep = "";
        for (X = 0; X < this->size(); X++) {
            OSTRM << sep << (*this)[X];
		sep = ",";
	}
	OSTRM << endl;
	OSTRM.close();
    }
    
    void printAppend(const std::string& Aname) const {
	std::size_t X;
	ofstream OSTRM;
	OSTRM.open(Aname, std::ios_base::app);
	if (!OSTRM.is_open()) {
		cerr << "Output file isn't open" << endl;
		exit(1);
	}
	string sep = "";
        for (X = 0; X < this->size(); X++) {
            OSTRM << sep << (*this)[X];
		sep = ",";
	}
	OSTRM << endl;
	OSTRM.close();
    }
    
    void printAppend(const std::string& Aname, const std::size_t precision) const {
	std::size_t X;
	ofstream OSTRM;
	OSTRM.open(Aname, std::ios_base::app);
	OSTRM.precision(dbl::max_digits10);
	OSTRM.setf(ios::fixed);
	if (!OSTRM.is_open()) {
		cerr << "Output file isn't open" << endl;
		exit(1);
	}
	string sep = "";
        for (X = 0; X < this->size(); X++) {
            OSTRM << sep << (*this)[X];
		sep = ",";
	}
	OSTRM << endl;
	OSTRM.close();
    }

    // Utility functions
    static size_type nElem(const std::string& Aname) {
        string str, line;
	ifstream Afile(Aname);
	std::size_t X = 0;
        while(getline(Afile, line) && !line.empty()) {
		istringstream issline(line);
            while(getline(issline, str, ',')) {
			X++;
		}
		issline.clear();
	}
	Afile.close();
	return X;
    }
};

// Free functions for mathematical operations
template<typename T>
vec<T> operator+(const T& scalar, const vec<T>& v) {
    return v + scalar;
}

template<typename T>
vec<T> operator-(const T& scalar, const vec<T>& v) {
    return -v + scalar;
}

template<typename T>
vec<T> operator*(const T& scalar, const vec<T>& v) {
    return v * scalar;
}

template<typename T>
vec<T> operator/(const T& scalar, const vec<T>& v) {
    vec<T> result(v.size());
    std::transform(v.begin(), v.end(), result.begin(),
                  [&scalar](const T& x) { return scalar / x; });
    return result;
}

//reads lrs lp .ext and returns vec
template <typename T>
inline vec<T> from_lp(const std::string& Iname)
{
	T i, j, f;
    size_t pos, X;
	vec<T> out(1);
    string line, str;
	ifstream Ifile(Iname);
	istringstream iss;
    while(getline(Ifile, line) && !line.empty()) {
		if (line[0] == ' ') break;
	}
	istringstream issline(line);
    while(getline(issline >> std::ws, str, ' ')) {
		pos = str.find('/');// fraction
		if (pos != string::npos) {
			// get numerator
			iss.str(str.substr(0, pos));
			iss >> i;
			iss.clear();
			// get denominator
			iss.str(str.substr(pos + 1));
			iss >> j;
			iss.clear();
			// calculate fraction
			f = (double) i / (double) j;
		}
        else {
			// otherwise convert int to double
			f = strtof(str.c_str(), NULL);
		}
		out = out.append(f);
		X++;
		str.clear();
	}
	Ifile.close();
    out = out.trunc(2, out.size() - 2);
	return out;
}

#endif
