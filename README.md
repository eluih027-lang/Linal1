# Лабораторная работа №1

## Сравнение методов решения СЛАУ: метод Гаусса и LU-разложение

Проект реализует и сравнивает несколько численных методов решения систем линейных алгебраических уравнений:

- метод Гаусса без выбора ведущего элемента;
- метод Гаусса с частичным выбором главного элемента по столбцу;
- LU-разложение без перестановок;
- прямую и обратную подстановки для треугольных систем;
- проверку точности на матрицах Гильберта;
- автоматическое сохранение результатов экспериментов в CSV-файлы.

Проект написан на языке **C** и собирается через **CMake**.

---

## Цель работы

Цель лабораторной работы — реализовать набор функций для решения СЛАУ методом Гаусса и методом LU-разложения, а также провести сравнительный анализ времени работы и точности этих методов.

Особое внимание уделяется сравнению обычного решения одной системы и случая, когда необходимо решить несколько систем с одинаковой матрицей, но разными правыми частями. В такой ситуации LU-разложение должно показывать преимущество, так как разложение матрицы выполняется только один раз.

---

## Реализованные методы

### 1. Метод Гаусса без выбора ведущего элемента

Метод приводит матрицу системы к верхнетреугольному виду с помощью прямого хода, после чего решение находится обратной подстановкой.

Особенности:

- простой алгоритм;
- не выполняет перестановку строк;
- может быть менее устойчивым при малых ведущих элементах.

---

### 2. Метод Гаусса с выбором главного элемента

На каждом шаге прямого хода выбирается строка с максимальным по модулю элементом в текущем столбце. После этого строки меняются местами.

Особенности:

- повышает численную устойчивость;
- уменьшает влияние ошибок округления;
- обычно даёт более надёжный результат на плохо обусловленных матрицах.

---

### 3. LU-разложение

Матрица `A` представляется в виде произведения:

```text
A = L * U
```

где:

- `L` — нижняя треугольная матрица;
- `U` — верхняя треугольная матрица.

После разложения система решается в два этапа:

```text
L * y = b
U * x = y
```

Особенность LU-разложения заключается в том, что при решении нескольких систем с одной и той же матрицей `A` разложение выполняется один раз, а для каждой новой правой части выполняются только две треугольные подстановки.

---

## Структура проекта

```text
.
├── CMakeLists.txt
├── README.md
├── report.md
├── include/
│   └── linalg.h
├── src/
│   ├── main.c
│   ├── linalg.c
│   └── experiments.c
└── csv/
    └── .gitkeep
```

### Описание файлов

| Файл | Назначение |
|---|---|
| `CMakeLists.txt` | Файл сборки CMake |
| `README.md` | Описание проекта и инструкция по запуску |
| `report.md` | Черновик отчёта по лабораторной работе |
| `include/linalg.h` | Объявления структур и функций |
| `src/main.c` | Точка входа, выбор режима запуска |
| `src/linalg.c` | Реализация матриц, методов Гаусса, LU, подстановок, невязки и ошибки |
| `src/experiments.c` | Эксперименты из задания и сохранение результатов в CSV |
| `csv/` | Папка для результатов экспериментов |

---

## Основные функции

| Функция | Назначение |
|---|---|
| `solve_gauss_no_pivot()` | Решение СЛАУ методом Гаусса без выбора ведущего элемента |
| `solve_gauss_pivot()` | Решение СЛАУ методом Гаусса с частичным выбором главного элемента |
| `lu_decompose()` | LU-разложение матрицы без перестановок |
| `forward_substitution()` | Прямая подстановка для нижнетреугольной системы |
| `backward_substitution()` | Обратная подстановка для верхнетреугольной системы |
| `solve_lu_ready()` | Решение системы при уже готовых матрицах `L` и `U` |
| `fill_random_matrix()` | Генерация случайной матрицы |
| `fill_random_vector()` | Генерация случайной правой части |
| `fill_hilbert_matrix()` | Генерация матрицы Гильберта |
| `residual_norm()` | Вычисление нормы невязки |
| `relative_error()` | Вычисление относительной ошибки |
| `experiment_single_system()` | Эксперимент 4.1 |
| `experiment_multiple_rhs()` | Эксперимент 4.2 |
| `experiment_hilbert()` | Эксперимент 4.3 |

---

## Сборка проекта

### Linux / macOS

```bash
mkdir build
cd build
cmake ..
cmake --build .
```

Запуск:

```bash
./gauss_lu all
```

---

### Windows PowerShell

```powershell
mkdir build
cd build
cmake ..
cmake --build .
```

Запуск:

```powershell
.\gauss_lu.exe all
```

Если исполняемый файл оказался внутри подпапки конфигурации, например `Debug`, запуск может выглядеть так:

```powershell
.\Debug\gauss_lu.exe all
```

---

## Режимы запуска

Программа поддерживает несколько режимов:

```bash
./gauss_lu all
./gauss_lu single
./gauss_lu multi
./gauss_lu hilbert
```

| Режим | Что выполняется |
|---|---|
| `all` | Все эксперименты |
| `single` | Сравнение времени решения одной системы |
| `multi` | Сравнение при нескольких правых частях |
| `hilbert` | Проверка точности на матрицах Гильберта |

Если аргумент не указан, по умолчанию запускается режим `all`.

---

## Результаты экспериментов

После запуска программа автоматически создаёт папку `csv` в рабочей директории и сохраняет результаты в CSV-файлы.

Если проект запускался из папки `build`, файлы будут находиться здесь:

```text
build/csv/
```

### Список CSV-файлов

| Файл | Раздел задания | Содержимое |
|---|---|---|
| `results_4_1.csv` | 4.1 | Время решения одной системы и невязки |
| `results_4_2.csv` | 4.2 | Время решения для нескольких правых частей |
| `results_4_3.csv` | 4.3 | Ошибки и невязки на матрицах Гильберта |

Названия файлов соответствуют пунктам задания:

- `4.1` — сравнение времени решения одной системы;
- `4.2` — множественные правые части;
- `4.3` — матрицы Гильберта.

---

## Проведённые эксперименты
Эксперимент 4.1 — сравнение времени решения одной системы
Эксперимент 4.2 — несколько правых частей
Эксперимент 4.3 — матрицы Гильберта


---

## Построение графиков

Для отчёта можно построить графики по CSV-файлам в Excel, Google Sheets или Google Colab.

Рекомендуемые графики:

| График | Файл | Куда вставлять в отчёт |
|---|---|---|
| Сравнение времени решения одной системы | `results1.csv` | Раздел 4.1 |
| Время LU-разложения и LU-решения | `results1.csv` | Раздел 4.1 |
| Сравнение при нескольких правых частях | `results2.csv` | Раздел 4.2 |
| Относительная ошибка на матрице Гильберта | `results3.csv` | Раздел 4.3 |
| Невязка на матрице Гильберта | `results3.csv` | Раздел 4.3 |

---

## Код для Google Colab

```python
import pandas as pd
import matplotlib.pyplot as plt

single = pd.read_csv("/content/results1.csv")
multiple = pd.read_csv("/content/results2.csv")
hilbert = pd.read_csv("/content/results3.csv")

single.columns = single.columns.str.strip()
multiple.columns = multiple.columns.str.strip()
hilbert.columns = hilbert.columns.str.strip()

plt.figure(figsize=(10, 6))
plt.plot(single["n"], single["gauss_no_pivot_s"], marker="o", label="Gauss")
plt.plot(single["n"], single["gauss_pivot_s"], marker="o", label="Gauss Pivot")
plt.plot(single["n"], single["lu_total_s"], marker="o", label="LU")
plt.xlabel("n")
plt.ylabel("Time (s)")
plt.title("Single System")
plt.grid(True)
plt.legend()
plt.savefig("/content/graph_4_1_single_system.png", dpi=300, bbox_inches="tight")
plt.show()

plt.figure(figsize=(10, 6))
plt.plot(single["n"], single["lu_decompose_s"], marker="o", label="LU Decomposition")
plt.plot(single["n"], single["lu_solve_s"], marker="o", label="LU Solve")
plt.plot(single["n"], single["lu_total_s"], marker="o", label="LU Total")
plt.xlabel("n")
plt.ylabel("Time (s)")
plt.title("LU Parts")
plt.grid(True)
plt.legend()
plt.savefig("/content/graph_4_1_lu_parts.png", dpi=300, bbox_inches="tight")
plt.show()

plt.figure(figsize=(10, 6))
plt.plot(multiple["k"], multiple["gauss_pivot_total_s"], marker="o", label="Gauss Pivot")
plt.plot(multiple["k"], multiple["lu_total_s"], marker="o", label="LU")
plt.xlabel("k")
plt.ylabel("Time (s)")
plt.title("Multiple RHS")
plt.grid(True)
plt.legend()
plt.savefig("/content/graph_4_2_multiple_rhs.png", dpi=300, bbox_inches="tight")
plt.show()

plt.figure(figsize=(10, 6))
for method in hilbert["method"].unique():
    data = hilbert[hilbert["method"] == method]
    plt.plot(data["n"], data["relative_error"], marker="o", label=method)
plt.xlabel("n")
plt.ylabel("Relative Error")
plt.title("Hilbert Error")
plt.yscale("log")
plt.grid(True)
plt.legend()
plt.savefig("/content/graph_4_3_hilbert_error.png", dpi=300, bbox_inches="tight")
plt.show()

plt.figure(figsize=(10, 6))
for method in hilbert["method"].unique():
    data = hilbert[hilbert["method"] == method]
    plt.plot(data["n"], data["residual"], marker="o", label=method)
plt.xlabel("n")
plt.ylabel("Residual")
plt.title("Hilbert Residual")
plt.yscale("log")
plt.grid(True)
plt.legend()
plt.savefig("/content/graph_4_3_hilbert_residual.png", dpi=300, bbox_inches="tight")
plt.show()
```

---

## Воспроизводимость результатов

В программе используется фиксированный seed:

```c
srand(42);
```

Это означает, что при одинаковых условиях запуска случайные матрицы и правые части будут генерироваться одинаково. Такой подход нужен для воспроизводимости экспериментов.

Для случайных матриц дополнительно используется диагональное преобладание. Это снижает вероятность вырожденности случайных матриц и позволяет корректно тестировать LU-разложение без перестановок.

