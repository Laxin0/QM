#include <iostream>
#include <iomanip>
#include <array>
#include <vector>
#include <cmath>
#include <algorithm>
#include <cassert>
#include <optional>

#include <assert.h>

class Complex {
public:
	constexpr Complex()
		: m_re(0)
		, m_im(0)
	{
	}

	constexpr Complex(double re)
		: m_re(re)
		, m_im(0)
	{
	}

	constexpr Complex(double re, double im)
		: m_re(re)
		, m_im(im)
	{
	}

	constexpr static Complex Polar(double r, double phi) {
		return Complex(r * cos(phi), r * sin(phi));
	}

	constexpr double Re() const { return m_re; }
	constexpr double Im() const { return m_im; }
    double Mag() const { return sqrt(m_re * m_re + m_im * m_im); }
	double Arg() const { return atan2(m_im, m_re); }

private:
	double m_re;
	double m_im;
};

static constexpr Complex I(0, 1);
static constexpr double PI(3.1415926535897932384626);
static constexpr double SQRT2(1.41421356237309504880168);

constexpr Complex operator+(const Complex& a, const Complex& b) {
	return Complex(a.Re() + b.Re(), a.Im() + b.Im());
}

constexpr Complex& operator+=(Complex& a, const Complex& b) {
	a = Complex(a.Re() + b.Re(), a.Im() + b.Im());
	return a;
}

constexpr Complex operator-(const Complex& a, const Complex& b) {
	return Complex(a.Re() - b.Re(), a.Im() - b.Im());
}

constexpr Complex operator-(const Complex& a) {
	return Complex(-a.Re(), -a.Im());
}

constexpr Complex operator*(const Complex& a, const Complex& b) {
	return Complex(a.Re() * b.Re() - a.Im() * b.Im(),
		a.Im() * b.Re() + a.Re() * b.Im());
}

constexpr bool operator==(const Complex& a, const Complex& b) {
	return (a.Re() - b.Re()) <= std::numeric_limits<double>::epsilon() &&
		(a.Im() - b.Im()) <= std::numeric_limits<double>::epsilon();
}

constexpr Complex operator!=(const Complex& a, const Complex& b) {
	return !(a == b);
}

constexpr Complex operator/(const Complex& a, const Complex& b) {
	double den = b.Re() * b.Re() + b.Im() * b.Im();
	return Complex((a.Re() * b.Re() + a.Im() * b.Im()) / den,
		(a.Im() * b.Re() - a.Re() * b.Im()) / den);
}

std::ostream& operator<<(std::ostream& os, const Complex& a) {
	return os << a.Re() << " " << (a.Im() < 0 ? "-" : "+") << " " << fabs(a.Im()) << "i";
}

constexpr Complex Conj(const Complex& z) {
	return Complex{z.Re(), -z.Im()};
}

template<size_t Rows, size_t Columns, class T>
class Matrix {
public:
	constexpr Matrix()
		: m_items(Rows * Columns)
	{};

	constexpr Matrix(std::initializer_list<T> items)
		: m_items(items)
	{
		assert(items.size() == Rows * Columns);
	}

	constexpr T At(size_t r, size_t c) const {
		return m_items[r * Columns + c];
	}

	constexpr T& At(size_t r, size_t c){
		return m_items[r * Columns + c];
	}

	//T Det() const {
	//	assert(Rows == Columns);
	//	if (Rows == 1) return At(0, 0);
	//	if (Rows == 2) return m_items[0] * m_items[3] - m_items[1] * m_items[2];

	//	Matrix<Rows, Columns, T> triang = *this * (1/At(0, 0));

	//	for (size_t j = 0; j < Rows; ++j) {
	//		for (size_t r = j+1; r < Rows; ++r) {
	//			for (size_t c = j; c < Columns; ++c) {
	//				triang.At(r, c) = triang.At(r, c) - triang.At(r, j) / triang.At(j, j) * triang.At(j, c);
	//			}
	//		}
	//	}
	//	triang.At(0, 0) = 1;
	//	for (size_t k = 1; k < Rows-1; ++k) {
	//		for (size_t i = k + 1; i < Rows; ++i) {
	//			for (size_t j = k+1; j < Columns; ++j) {
	//				triang.At(i, j) = (triang.At(i, j)*triang.At(k, k) - triang.At(i, k)*triang.At(k, j))/triang.At(k-1, k-1);
	//			}
	//		}
	//	}

	//	T result = triang.At(0, 0);
	//	for (size_t i = 1; i < Rows; ++i) {
	//		result *= triang.At(i, i);
	//	}
	//	return result;
	//}
private:
	std::vector<T> m_items;
};

template<size_t Rows, size_t Columns, class T>
std::ostream& operator<<(std::ostream& os, const Matrix<Rows, Columns, T>& m){
	for (size_t r = 0; r < Rows; ++r) {
		for (size_t c = 0; c < Columns; ++c) {
			os << m.At(r, c) << " ";
		}
		os << std::endl;
	}
	return os;
}

template<size_t Rows, size_t Columns, class T>
Matrix<Rows, Columns, T> operator+(const Matrix<Rows, Columns, T>& a, const Matrix<Rows, Columns, T>& b) {
	Matrix<Rows, Columns, T> result;
	for (size_t r = 0; r < Rows; ++r) {
		for (size_t c = 0; c < Columns; ++c) {
			result.At(r, c) = a.At(r, c) + b.At(r, c);
		}
	}
	return result;
}

template<size_t Rows, size_t Columns, class T>
Matrix<Rows, Columns, T> operator-(const Matrix<Rows, Columns, T>& a, const Matrix<Rows, Columns, T>& b) {
	Matrix<Rows, Columns, T> result;
	for (size_t r = 0; r < Rows; ++r) {
		for (size_t c = 0; c < Columns; ++c) {
			result.At(r, c) = a.At(r, c) - b.At(r, c);
		}
	}
	return result;
}

template<size_t Rows, size_t Columns, class T>
Matrix<Rows, Columns, T> operator*(const Matrix<Rows, Columns, T>& a, const T& b) {
	Matrix<Rows, Columns, T> result;
	for (size_t r = 0; r < Rows; ++r) {
		for (size_t c = 0; c < Columns; ++c) {
			result.At(r, c) = a.At(r, c) * b;
		}
	}
	return result;
}

template<size_t Rows, size_t Columns, class T>
Matrix<Rows, Columns, T> operator*(const T& b, const Matrix<Rows, Columns, T>& a) {
	return a*b;
}

template<size_t Rows, size_t Columns, size_t Columns2, class T>
Matrix<Rows, Columns2, T> operator*(const Matrix<Rows, Columns, T>& a, const Matrix<Columns, Columns2, T>& b) {
	Matrix<Rows, Columns2, T> result;
	for (size_t r = 0; r < Rows; ++r) {
		for (size_t c = 0; c < Columns2; ++c) {
			T cell_result = a.At(r, 0) * b.At(0, c);
			for (size_t i = 1; i < Columns; ++i) {
				cell_result += a.At(r, i) * b.At(i, c);
			}
			result.At(r, c) = cell_result;
		}
	}
	return result;
}

template<size_t Rows, size_t Columns, class T>
Matrix<Columns, Rows, T> Transpose(const Matrix<Rows, Columns, T>& a) {
	Matrix<Columns, Rows, T> result;
	for (size_t r = 0; r < Rows; ++r) {
		for (size_t c = 0; c < Columns; ++c) {
			result.At(c, r) = a.At(r, c);
		}
	}
	return result;
}

template<size_t Rows, size_t Columns, size_t Rows2, size_t Columns2, class T>
Matrix<Rows * Rows2, Columns * Columns2, T> Kron(const Matrix<Rows, Columns, T>& a, const Matrix<Rows2, Columns2, T>& b) {
	Matrix<Rows*Rows2, Columns*Columns2, T> result;
	for (size_t ra = 0; ra < Rows; ++ra) {
		for (size_t ca = 0; ca < Columns; ++ca) {
			for (size_t rb = 0; rb < Rows2; ++rb) {
				for (size_t cb = 0; cb < Columns2; ++cb) {
					result.At(ra * Rows2 + rb, ca * Columns2 + cb) = a.At(ra, ca) * b.At(rb, cb);
				}
			}
		}
	}
	return result;
}

template<size_t Rows, size_t Columns, class Complex>
constexpr Matrix<Rows, Columns, Complex> Conj(const Matrix<Rows, Columns, Complex>& m) {
	Matrix<Rows, Columns, Complex> result(m);
	for (size_t i = 0; i < Rows; ++i) {
		for (size_t j = 0; j < Columns; ++j) {
			result.At(i, j) = Conj(result.At(i, j));
		}
	}
	return result;
}

Complex Normalize(const Complex& z) {
	double mag = z.Mag();
	return z / mag;
}

class State {
public:
	State() = delete;

	inline static constexpr Matrix<2, 1, Complex> Zero()  { return Matrix<2, 1, Complex>{1., 0. }; }
	inline static constexpr Matrix<2, 1, Complex> One()   { return Matrix<2, 1, Complex>{0., 1.}; }
	inline static constexpr Matrix<2, 1, Complex> Plus()  { return Matrix<2, 1, Complex>{1. / SQRT2, 1. / SQRT2}; }
	inline static constexpr Matrix<2, 1, Complex> Minus() { return Matrix<2, 1, Complex>{1. / SQRT2, -1. / SQRT2}; }
	inline static constexpr Matrix<2, 1, Complex> PlusI()  { return Matrix<2, 1, Complex>{1. / SQRT2, I / SQRT2}; }
	inline static constexpr Matrix<2, 1, Complex> MinusI()  { return Matrix<2, 1, Complex>{1. / SQRT2, -I / SQRT2}; }
};

template<size_t Rows>
Matrix<Rows, 1, Complex> NormalizeState(const Matrix<Rows, 1, Complex>& m) {
	Matrix<Rows, 1, Complex> result;
	double den = 0;
	for (size_t i = 0; i < Rows; ++i) {
		double mag = m.At(i, 0).Mag();
		den += mag * mag;
	}
	assert(den > std::numeric_limits<double>::epsilon());
	den = sqrt(den);
	for (size_t i = 0; i < Rows; ++i) {
		result.At(i, 0) = m.At(i, 0) / den;
	}
	return result;
}

// 0 is less significant bit
template<size_t Rows>
double ProbabilityOfQBit(size_t index) {
	
}

int main()
{
	Matrix<2, 2, Complex> ID = {
		1, 0,
		0, 1
	};

	Matrix<2, 2, Complex> X = {
		0, 1,
		1, 0
	};

	Matrix<2, 2, Complex> Y = {
		0, -I,
		I,  0
	};

	Matrix<2, 2, Complex> Z = {
		1,  0,
		0, -1
	};

	Matrix<2, 2, Complex> S = {
		1,  0,
		0, Complex::Polar(1, -PI / 2.)
	};

	Matrix<2, 2, Complex> T = {
		1,  0,
		0, Complex::Polar(1, -PI / 4.)
	};

	Matrix<2, 2, Complex> H = Matrix<2, 2, Complex>{
		1, 1,
		1, -1
	} *static_cast<Complex>(1 / sqrt(2));

	Matrix<4, 4, Complex> m = {
		1, 5, 6, 2,
	   -3, 3, 9, 6,
		3, 9, 1,-8,
		2, 2,-5, 3,
	};

	Matrix<2, 2, Complex> m2 = {
		0, 5,
		6, 7,
	};

	Matrix<4, 4, Complex> CNOT = {
		1, 0, 0, 0,
		0, 1, 0, 0,
		0, 0, 0, 1,
		0, 0, 1, 0
	};

	std::cout.precision(3);

	Matrix<4, 1, Complex> state = {
		1. / sqrt(3),
		1. / sqrt(3),
		1. / sqrt(3),
		0
	};

	Matrix<2, 2, Complex> M1 = {
		0, 0,
		0, 1
	};

	Matrix<2, 2, Complex> M0 = {
		1, 0,	
		0, 0
	};

	std::cout << NormalizeState(M1 * State::One()) << std::endl;
	//std::cout << NormalizeState(M1 * State::Zero()) << std::endl;
	std::cout << NormalizeState(M1 * State::Minus()) << std::endl;
	std::cout << NormalizeState(M1 * State::Plus()) << std::endl;
	std::cout << NormalizeState(M1 * State::PlusI()) << std::endl;
	std::cout << NormalizeState(M1 * State::MinusI()) << std::endl;

	//std::cout << NormalizeState(M0 * State::One()) << std::endl;
	std::cout << NormalizeState(M0 * State::Zero()) << std::endl;
	std::cout << NormalizeState(M0 * State::Minus()) << std::endl;
	std::cout << NormalizeState(M0 * State::Plus()) << std::endl;
	std::cout << NormalizeState(M0 * State::PlusI()) << std::endl;
	std::cout << NormalizeState(M0 * State::MinusI()) << std::endl;

	//state = Mesure0 * state;
	//std::cout << state << std::endl;
	//state = state * Kron(ID, H);
	//state = state * CNOT;
	//for (int i = 0; i < 4; ++i) {
	//	std::cout << i << ": " << (state.At(0, i) * state.At(0, i)).Mag() << std::endl;
	//}
}
