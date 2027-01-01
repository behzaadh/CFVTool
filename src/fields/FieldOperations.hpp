/**
 * @file FieldOperations.hpp
 * @brief Elementwise arithmetic, comparisons and function evaluation on fields.
 *
 * @details
 * These operators mirror the MATLAB classes `CellVariable`, `FaceVariable` and `CellVector`,
 * so a mobility can be written as `lw * funceval(krw, sw_face)`. Every operation works on two
 * fields of the same type, or on a field and a number, and returns a new field.
 *
 * | MATLAB | C++ |
 * |--------|-----|
 * | `a.*b`, `a./b`, `a.^b` | `a * b`, `a / b`, `pow(a, b)` |
 * | `a & b`, `a \| b`, `~a` | `a & b`, `a \| b`, `!a` |
 * | `a >= b` | `a >= b`, a field of 0 and 1 |
 *
 * Operations include the ghost layer. The corner ghosts of a field are zero and no operator
 * reads them, so a division can leave NaN there; use `interiorValues` before taking a norm.
 *
 * Theory: @ref fields.
 */

#ifndef CFVTOOL_FIELD_OPERATIONS_H
#define CFVTOOL_FIELD_OPERATIONS_H

#include "fields/FieldVariables.hpp"

#include <array>
#include <cmath>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>

namespace CFVTool
{
    namespace internal
    {

        template <typename T>
        struct IsField : std::false_type
        {
        };
        template <>
        struct IsField<CellVariable> : std::true_type
        {
        };
        template <>
        struct IsField<FaceVariable> : std::true_type
        {
        };
        template <>
        struct IsField<CellVector> : std::true_type
        {
        };

        inline std::array<const MatrixXd *, 1> components(const CellVariable &f) { return {{&f.Value}}; }
        inline std::array<const MatrixXd *, 3> components(const FaceVariable &f)
        {
            return {{&f.Xvalue, &f.Yvalue, &f.Zvalue}};
        }
        inline std::array<const MatrixXd *, 3> components(const CellVector &f)
        {
            return {{&f.Xvalue, &f.Yvalue, &f.Zvalue}};
        }

        /** @brief Read access to a field or a number, checked against the shape of the result. */
        template <typename T, bool = IsField<T>::value>
        struct Operand
        {
            template <typename Field>
            Operand(const T &value, const Field &) : value_(static_cast<double>(value)) {}
            void select(std::size_t) {}
            double operator[](Eigen::Index) const { return value_; }

        private:
            double value_;
        };

        template <typename T>
        struct Operand<T, true>
        {
            Operand(const T &field, const T &shape) : parts_(components(field))
            {
                const auto expected = components(shape);
                for (std::size_t c = 0; c < parts_.size(); ++c)
                {
                    if (parts_[c]->rows() != expected[c]->rows() || parts_[c]->cols() != expected[c]->cols())
                    {
                        throw std::invalid_argument("CFVTool: fields in an expression have different sizes");
                    }
                }
            }
            void select(std::size_t c) { data_ = parts_[c]->data(); }
            double operator[](Eigen::Index i) const { return data_[i]; }

        private:
            decltype(components(std::declval<const T &>())) parts_;
            const double *data_ = nullptr;
        };

        template <typename F, typename... Operands>
        void evaluateInto(MatrixXd &out, std::size_t component, const F &f, Operands &...operands)
        {
            (operands.select(component), ...);
            double *values = out.data();
            for (Eigen::Index i = 0; i < out.size(); ++i)
            {
                values[i] = static_cast<double>(f(operands[i]...));
            }
        }

        /** @brief `f(args...)` for every element. \p shape supplies the mesh and the size. */
        template <typename Field, typename F, typename... Args>
        Field mapFields(const Field &shape, const F &f, const Args &...args)
        {
            static_assert(((std::is_same<Args, Field>::value || std::is_arithmetic<Args>::value) && ...),
                          "every argument must be a number or a field of the same type");
            Field result = shape;
            const auto parts = components(result);
            std::tuple<Operand<Args>...> operands{Operand<Args>(args, shape)...};
            for (std::size_t c = 0; c < parts.size(); ++c)
            {
                std::apply([&](auto &...o)
                           { evaluateInto(const_cast<MatrixXd &>(*parts[c]), c, f, o...); },
                           operands);
            }
            return result;
        }

        /** @brief The field operand of a binary expression. */
        template <typename A, typename B>
        const auto &fieldOf(const A &a, const B &b)
        {
            if constexpr (IsField<A>::value)
            {
                return a;
            }
            else
            {
                return b;
            }
        }

        template <typename A, typename B>
        constexpr bool areOperands = (IsField<A>::value && (std::is_same<A, B>::value || std::is_arithmetic<B>::value)) ||
                                     (std::is_arithmetic<A>::value && IsField<B>::value);

        template <typename A, typename B>
        using BinaryResult =
            std::enable_if_t<areOperands<A, B>, std::conditional_t<IsField<A>::value, A, B>>;

        template <typename A>
        using UnaryResult = std::enable_if_t<IsField<A>::value, A>;

    } // namespace internal

/**
 * @defgroup cfvtool_field_operations Field arithmetic
 * @brief Elementwise operators and functions on cell and face fields.
 * @{
 */

/** @brief Defines a binary function of two fields, or of a field and a number. */
#define CFVTOOL_FIELD_BINARY(NAME, EXPRESSION)                                                                    \
    template <typename A, typename B>                                                                             \
    internal::BinaryResult<A, B> NAME(const A &a, const B &b)                                                     \
    {                                                                                                             \
        return internal::mapFields(internal::fieldOf(a, b), [](double x, double y) { return EXPRESSION; }, a, b); \
    }

    CFVTOOL_FIELD_BINARY(operator+, x + y)
    CFVTOOL_FIELD_BINARY(operator-, x - y)
    CFVTOOL_FIELD_BINARY(operator*, x *y)
    CFVTOOL_FIELD_BINARY(operator/, x / y)
    CFVTOOL_FIELD_BINARY(pow, std::pow(x, y))

    // Comparisons and logic give fields of 0 and 1, as in MATLAB. They do not return bool.
    CFVTOOL_FIELD_BINARY(operator>, x > y)
    CFVTOOL_FIELD_BINARY(operator>=, x >= y)
    CFVTOOL_FIELD_BINARY(operator<, x < y)
    CFVTOOL_FIELD_BINARY(operator<=, x <= y)
    CFVTOOL_FIELD_BINARY(operator==, x == y)
    CFVTOOL_FIELD_BINARY(operator!=, x != y)
    CFVTOOL_FIELD_BINARY(operator&, x != 0.0 && y != 0.0)
    CFVTOOL_FIELD_BINARY(operator|, x != 0.0 || y != 0.0)

#undef CFVTOOL_FIELD_BINARY

/** @brief Defines a function of one field. */
#define CFVTOOL_FIELD_UNARY(NAME, EXPRESSION)                                  \
    template <typename A>                                                      \
    internal::UnaryResult<A> NAME(const A &a)                                  \
    {                                                                          \
        return internal::mapFields(a, [](double x) { return EXPRESSION; }, a); \
    }

    CFVTOOL_FIELD_UNARY(operator-, -x)
    CFVTOOL_FIELD_UNARY(operator+, x)
    CFVTOOL_FIELD_UNARY(operator!, x == 0.0)
    CFVTOOL_FIELD_UNARY(abs, std::fabs(x))
    CFVTOOL_FIELD_UNARY(sqrt, std::sqrt(x))
    CFVTOOL_FIELD_UNARY(exp, std::exp(x))
    CFVTOOL_FIELD_UNARY(log, std::log(x))
    CFVTOOL_FIELD_UNARY(atan, std::atan(x))

#undef CFVTOOL_FIELD_UNARY

    /** @name In-place arithmetic
     * @{ */
    template <typename A, typename B>
    std::enable_if_t<internal::IsField<A>::value && internal::areOperands<A, B>, A &> operator+=(A &a, const B &b) { return a = a + b; }
    template <typename A, typename B>
    std::enable_if_t<internal::IsField<A>::value && internal::areOperands<A, B>, A &> operator-=(A &a, const B &b) { return a = a - b; }
    template <typename A, typename B>
    std::enable_if_t<internal::IsField<A>::value && internal::areOperands<A, B>, A &> operator*=(A &a, const B &b) { return a = a * b; }
    template <typename A, typename B>
    std::enable_if_t<internal::IsField<A>::value && internal::areOperands<A, B>, A &> operator/=(A &a, const B &b) { return a = a / b; }
    /** @} */

    /**
     * @brief Apply a function to every element of one or more cell fields.
     * @param f Function of as many `double` arguments as there are fields, returning a number.
     * @param first First field; supplies the mesh.
     * @param rest More cell fields, or numbers for arguments that are constant.
     *
     * MATLAB passes whole arrays to `f`; here `f` receives one value at a time.
     */
    template <typename F, typename... Args>
    CellVariable celleval(const F &f, const CellVariable &first, const Args &...rest)
    {
        return internal::mapFields(first, f, first, rest...);
    }

    /** @brief Apply a function to every element of one or more face fields. @see celleval */
    template <typename F, typename... Args>
    FaceVariable funceval(const F &f, const FaceVariable &first, const Args &...rest)
    {
        return internal::mapFields(first, f, first, rest...);
    }

    /** @} */ // cfvtool_field_operations

} // namespace CFVTool

#endif // CFVTOOL_FIELD_OPERATIONS_H
