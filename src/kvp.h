#ifndef HEADERFILE_KVP_
#define HEADERFILE_KVP_

#include <utility>
#include <functional>

template <typename T, typename U>
class kvp {
public:
    using first_type = T;
    using second_type = U;
    using pair_type = std::pair<T, U>;

    // Constructors
    kvp() : data_(T{}, U{}) {}
    
    kvp(const T& first, const U& second) : data_(first, second) {}
    
    kvp(T&& first, U&& second) : data_(std::move(first), std::move(second)) {}
    
    kvp(const kvp& other) = default;
    
    kvp(kvp&& other) noexcept = default;
    
    // Assignment operators
    kvp& operator=(const kvp& other) = default;
    
    kvp& operator=(kvp&& other) noexcept = default;
    
    // Destructor
    ~kvp() = default;

    // Access to members
    T& first() { return data_.first; }
    const T& first() const { return data_.first; }
    
    U& second() { return data_.second; }
    const U& second() const { return data_.second; }

    // Direct member access (for compatibility) - using different names to avoid conflicts
    T& first_ref() { return data_.first; }
    U& second_ref() { return data_.second; }

    // Conversion to std::pair
    operator pair_type() const { return data_; }
    
    // Construction from std::pair
    kvp(const pair_type& p) : data_(p) {}
    kvp(pair_type&& p) : data_(std::move(p)) {}
    
    kvp& operator=(const pair_type& p) {
        data_ = p;
        return *this;
    }
    
    kvp& operator=(pair_type&& p) {
        data_ = std::move(p);
        return *this;
    }

    // Swap operation
    kvp<U, T> swap() const {
        return kvp<U, T>(this->second(), this->first());
    }
    
    void swap(kvp& other) noexcept {
        pair_type temp = data_;
        data_ = other.data_;
        other.data_ = temp;
    }

    // Comparison operators
    bool operator==(const kvp& other) const {
        return data_ == other.data_;
    }
    
    bool operator!=(const kvp& other) const {
        return data_ != other.data_;
    }
    
    bool operator<(const kvp& other) const {
        return data_ < other.data_;
    }
    
    bool operator<=(const kvp& other) const {
        return data_ <= other.data_;
    }
    
    bool operator>(const kvp& other) const {
        return data_ > other.data_;
    }
    
    bool operator>=(const kvp& other) const {
        return data_ >= other.data_;
    }

    // Comparison with std::pair
    bool operator==(const pair_type& other) const {
        return data_ == other;
    }
    
    bool operator!=(const pair_type& other) const {
        return data_ != other;
    }
    
    bool operator<(const pair_type& other) const {
        return data_ < other;
    }
    
    bool operator<=(const pair_type& other) const {
        return data_ <= other;
    }
    
    bool operator>(const pair_type& other) const {
        return data_ > other;
    }
    
    bool operator>=(const pair_type& other) const {
        return data_ >= other;
    }

    // Structured binding support
    template<std::size_t I>
    auto get() -> decltype(std::get<I>(std::declval<pair_type>())) {
        return std::get<I>(data_);
    }
    
    template<std::size_t I>
    auto get() const -> decltype(std::get<I>(std::declval<const pair_type>())) {
        return std::get<I>(data_);
    }

private:
    pair_type data_;
};

// Free swap function
template<typename T, typename U>
void swap(kvp<T, U>& a, kvp<T, U>& b) noexcept {
    a.swap(b);
}

// Comparison with std::pair (free functions)
template<typename T, typename U>
bool operator==(const std::pair<T, U>& lhs, const kvp<T, U>& rhs) {
    return lhs == static_cast<std::pair<T, U>>(rhs);
}

template<typename T, typename U>
bool operator!=(const std::pair<T, U>& lhs, const kvp<T, U>& rhs) {
    return lhs != static_cast<std::pair<T, U>>(rhs);
}

template<typename T, typename U>
bool operator<(const std::pair<T, U>& lhs, const kvp<T, U>& rhs) {
    return lhs < static_cast<std::pair<T, U>>(rhs);
}

template<typename T, typename U>
bool operator<=(const std::pair<T, U>& lhs, const kvp<T, U>& rhs) {
    return lhs <= static_cast<std::pair<T, U>>(rhs);
}

template<typename T, typename U>
bool operator>(const std::pair<T, U>& lhs, const kvp<T, U>& rhs) {
    return lhs > static_cast<std::pair<T, U>>(rhs);
}

template<typename T, typename U>
bool operator>=(const std::pair<T, U>& lhs, const kvp<T, U>& rhs) {
    return lhs >= static_cast<std::pair<T, U>>(rhs);
}

// Utility functions
template<typename T, typename U>
kvp<T, U> make_kvp(const T& first, const U& second) {
    return kvp<T, U>(first, second);
}

template<typename T, typename U>
kvp<T, U> make_kvp(T&& first, U&& second) {
    return kvp<T, U>(std::forward<T>(first), std::forward<U>(second));
}

// Specialization for std::tuple_size and std::tuple_element (for structured bindings)
namespace std {
    template<typename T, typename U>
    struct tuple_size<kvp<T, U>> : integral_constant<size_t, 2> {};
    
    template<typename T, typename U>
    struct tuple_element<0, kvp<T, U>> {
        using type = T;
    };
    
    template<typename T, typename U>
    struct tuple_element<1, kvp<T, U>> {
        using type = U;
    };
}

#endif
