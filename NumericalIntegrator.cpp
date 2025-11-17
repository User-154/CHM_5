#include <iostream>
#include <iomanip>
#include <cmath>
#include <functional>
#include <vector>
#include <sstream>

using namespace std;

class NumericalIntegrator {
public:
    NumericalIntegrator() {}

    // Метод Симпсона (парабол)
    double simpson(function<double(double)> f, double a, double b, int n) {
        if (n % 2 != 0) {
            n++;
        }

        double h = (b - a) / n;
        double integral = f(a) + f(b);

        for (int i = 1; i < n; i += 2) {
            double x = a + i * h;
            integral += 4.0 * f(x);
        }

        for (int i = 2; i < n - 1; i += 2) {
            double x = a + i * h;
            integral += 2.0 * f(x);
        }

        return integral * h / 3.0;
    }

    // Квадратура Гаусса с 4 узлами
    double gauss_quadrature_4point(function<double(double)> f, double a, double b) {
        // Узлы и веса для 4-точечной квадратуры Гаусса на интервале [-1, 1]
        const double nodes[4] = {
            -sqrt(3.0 / 7.0 - (2.0 / 7.0) * sqrt(6.0 / 5.0)),
            -sqrt(3.0 / 7.0 + (2.0 / 7.0) * sqrt(6.0 / 5.0)),
            sqrt(3.0 / 7.0 - (2.0 / 7.0) * sqrt(6.0 / 5.0)),
            sqrt(3.0 / 7.0 + (2.0 / 7.0) * sqrt(6.0 / 5.0))
        };

        const double weights[4] = {
            (18.0 + sqrt(30.0)) / 36.0,
            (18.0 - sqrt(30.0)) / 36.0,
            (18.0 + sqrt(30.0)) / 36.0,
            (18.0 - sqrt(30.0)) / 36.0
        };

        double jacobian = (b - a) / 2.0;
        double midpoint = (a + b) / 2.0;

        double integral = 0.0;
        for (int i = 0; i < 4; i++) {
            double x_transformed = midpoint + jacobian * nodes[i];
            integral += weights[i] * f(x_transformed);
        }

        return integral * jacobian;
    }

    // Составная квадратура Гаусса
    double integrate_composite_gauss(function<double(double)> f, double a, double b, int n_segments = 10) {
        double h = (b - a) / n_segments;
        double integral = 0.0;

        for (int i = 0; i < n_segments; i++) {
            double a_segment = a + i * h;
            double b_segment = a + (i + 1) * h;
            integral += gauss_quadrature_4point(f, a_segment, b_segment);
        }

        return integral;
    }

    // Правило Рунге для оценки погрешности
    double runge_error_estimate(double I_h, double I_h2, int order) {
        return abs(I_h2 - I_h) / (pow(2, order) - 1);
    }

    // Уточнение по Ричардсону
    double richardson_extrapolation(double I_h, double I_h2, int order) {
        return I_h2 + (I_h2 - I_h) / (pow(2, order) - 1);
    }
};

// Исходная функция phi(x) = sin(x) + exp(x)
double phi(double x) {
    return sin(x) + exp(x);
}

// Точное значение интеграла I^* = (sin(x) + e^x)dx от a до b
double exact_integral(double a, double b) {
    return (-cos(b) + exp(b)) - (-cos(a) + exp(a));
}

// Функция для форматирования
string format_scientific(double value, int precision) {
    stringstream ss;
    ss << scientific << setprecision(precision) << value;
    string result = ss.str();

    size_t pos = result.find('e');
    if (pos != string::npos && result[pos + 2] == '0') {
        result = result.substr(0, pos + 2) + result.substr(pos + 3);
    }

    return result;
}

class Analysis {
public:
    static void run_analysis() {
        NumericalIntegrator integrator;
        double a = 0.01, b = 0.44;
        double base_h = (b - a) / 10.0;
        double I_exact = exact_integral(a, b);

        print_header("Численное интегрирование:");
        cout << "Функция: φ(x) = sin(x) + exp(x)" << endl;
        cout << "Интервал: [" << a << ", " << b << "]" << endl;
        cout << "Точное значение: I* = " << setprecision(12) << I_exact << endl;
        print_separator();

        // Анализ метода Симпсона
        print_section("Метод Симпсона");
        print_method_table(integrator, a, b, I_exact, "Симпсон", false);

        // Анализ квадратуры Гаусса
        print_section("Квадратура Гаусса (4 узла)");
        print_method_table(integrator, a, b, I_exact, "Гаусс", true);

        // Анализ по правилу Рунге
        print_section("Анализ погрешности:");
        runge_analysis(integrator, a, b, I_exact);
    }

private:
    static void print_header(const string& title) {
        cout << "\n" << string(80, '=') << endl;
        cout << " " << title << endl;
        cout << string(80, '=') << endl;
    }

    static void print_section(const string& section) {
        cout << "\n" << string(60, '-') << endl;
        cout << " " << section << endl;
        cout << string(60, '-') << endl;
    }

    static void print_separator() {
        cout << string(80, '-') << endl;
    }

    static void print_method_table(NumericalIntegrator& integrator, double a, double b,
        double I_exact, const string& method, bool is_gauss) {
        vector<double> hs;
        double base_h = (b - a) / 10.0;

        for (int refinement : {1, 2, 4}) {
            hs.push_back(base_h / refinement);
        }

        // Заголовок таблицы
        cout << setw(12) << "h"
            << setw(18) << "I_h"
            << setw(18) << "Погрешность"
            << setw(15) << "Порядок"
            << setw(20) << "Оценка Рунге" << endl;
        cout << string(83, '-') << endl;

        vector<double> integrals;

        // Вычисление интегралов
        for (double h : hs) {
            double I_h;
            if (is_gauss) {
                int n_segments = static_cast<int>((b - a) / h);
                I_h = integrator.integrate_composite_gauss(phi, a, b, n_segments);
            }
            else {
                int n_segments = static_cast<int>((b - a) / h);
                if (n_segments % 2 != 0) n_segments++;
                I_h = integrator.simpson(phi, a, b, n_segments);
            }
            integrals.push_back(I_h);
        }

        // Вывод результатов
        for (size_t i = 0; i < hs.size(); i++) {
            double h = hs[i];
            double I_h = integrals[i];
            double error = abs(I_h - I_exact);

            double order = 0.0;
            double runge_estimate = 0.0;

            if (i > 0) {
                // Вычисление порядка
                double error_prev = abs(integrals[i - 1] - I_exact);
                if (error_prev > 1e-15) {
                    order = log(error_prev / error) / log(2.0);
                }

                // Оценка Рунге
                int method_order = is_gauss ? 7 : 4;
                runge_estimate = integrator.runge_error_estimate(integrals[i - 1], I_h, method_order);
            }

            cout << setw(12) << fixed << setprecision(4) << h
                << setw(18) << fixed << setprecision(10) << I_h
                << setw(18) << scientific << setprecision(2) << error;

            if (i > 0) {
                cout << setw(15) << fixed << setprecision(2) << order;
            }
            else {
                cout << setw(15) << "-";
            }

            if (i > 0) {
                cout << setw(20) << scientific << setprecision(2) << runge_estimate;
            }
            else {
                cout << setw(20) << "-";
            }
            cout << endl;
        }
    }

    static void runge_analysis(NumericalIntegrator& integrator, double a, double b, double I_exact) {
        double h = (b - a) / 10.0;

        // Вычисление на трех сетках для метода Симпсона
        int n1 = static_cast<int>((b - a) / h);
        if (n1 % 2 != 0) n1++;
        int n2 = n1 * 2;
        int n4 = n1 * 4;

        double I_h = integrator.simpson(phi, a, b, n1);
        double I_h2 = integrator.simpson(phi, a, b, n2);
        double I_h4 = integrator.simpson(phi, a, b, n4);

        int k = 4; // порядок метода Симпсона
        double error_estimate = integrator.runge_error_estimate(I_h, I_h2, k);
        double I_refined = integrator.richardson_extrapolation(I_h, I_h2, k);

        cout << "Сетка h:   I_h   = " << setprecision(12) << I_h << endl;
        cout << "Сетка h/2: I_h2  = " << setprecision(12) << I_h2 << endl;
        cout << "Сетка h/4: I_h4  = " << setprecision(12) << I_h4 << endl;
        cout << "Оценка погрешности (Рунге): " << scientific << setprecision(4) << error_estimate << endl;
        cout << "Уточненное значение: " << fixed << setprecision(12) << I_refined << endl;
        cout << "Точное значение:     " << fixed << setprecision(12) << I_exact << endl;
        cout << "Погрешность уточненного: " << scientific << setprecision(4) << abs(I_refined - I_exact) << endl;

        // Анализ для метода Гаусса
        print_separator();
        cout << "\nАнализ для квадратуры Гаусса:" << endl;

        n1 = static_cast<int>((b - a) / h);
        n2 = n1 * 2;
        n4 = n1 * 4;

        I_h = integrator.integrate_composite_gauss(phi, a, b, n1);
        I_h2 = integrator.integrate_composite_gauss(phi, a, b, n2);
        I_h4 = integrator.integrate_composite_gauss(phi, a, b, n4);

        k = 7; // порядок 4-точечной квадратуры Гаусса
        error_estimate = integrator.runge_error_estimate(I_h, I_h2, k);
        I_refined = integrator.richardson_extrapolation(I_h, I_h2, k);

        cout << "Сетка h:   I_h   = " << setprecision(12) << I_h << endl;
        cout << "Сетка h/2: I_h2  = " << setprecision(12) << I_h2 << endl;
        cout << "Сетка h/4: I_h4  = " << setprecision(12) << I_h4 << endl;
        cout << "Оценка погрешности (Рунге): " << scientific << setprecision(4) << error_estimate << endl;
        cout << "Уточненное значение: " << fixed << setprecision(12) << I_refined << endl;
        cout << "Погрешность уточненного: " << scientific << setprecision(4) << abs(I_refined - I_exact) << endl;
    }
};

int main() {
    setlocale(LC_ALL, "Russian");

    cout << "Численное интегрирование и оценка погрешности" << endl;

    Analysis::run_analysis();

    cout << "\n" << string(80, '=') << endl;
    cout << "• Метод Симпсона: порядок точности k = 4" << endl;
    cout << "• Квадратура Гаусса (4 узла): порядок точности k = 7" << endl;
    cout << "• Правило Рунге: оценка погрешности |I - I_h| = |I_h - I_(h/2)| / (2^k - 1)" << endl;
    cout << string(80, '=') << endl;

    cout << "\nНажмите Enter для выхода...";
    cin.get();

    return 0;
}
