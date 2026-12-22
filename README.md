# Программный комплекс моделирования итеративного приёма сигналов $M$-FSK с кодами Рида — Соломона и $EM$-оцениванием параметров канала
# MATLAB/C-MEX Simulation Suite for Iterative $M$-FSK + Reed–Solomon Reception with EM Channel Parameter Estimation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25538356.svg)](https://doi.org/10.5281/zenodo.25538356)

[**Описание на русском языке**](#описание-комплекса-ru) | [**English Documentation**](#overview-en)

---

## Описание комплекса (RU)

Репозиторий содержит автономный вычислительный пакет на языках MATLAB и C (MEX) для статистического моделирования итеративных схем демодуляции и мягкого алгебраического декодирования Кёттера — Варди в радиолиниях декаметрового диапазона ($32$-FSK + коды Рида — Соломона над полем $\mathrm{GF}(32)$):

> **Авторы:** А. А. Малютин, М. Д. Портниченко, А. Н. Зюзин (АО НВП «ПРОТЕК», г. Воронеж, 2026).

Комплекс работает без внешних коммерческих библиотек (Communications Toolbox не требуется). Для ускорения вычислений методом Монте-Карло в состав пакета включён C-MEX модуль `src/kv_dec_M_mex.c`, выполняющий двумерную интерполяцию над $\mathrm{GF}(32)$ и рекурсивный поиск корней Рота — Рукенштейна в **65–70 раз быстрее** эталонного кода на MATLAB при полном побитовом совпадении выходных списков кодовых слов.

### Реализованные алгоритмы и проверяемые свойства

1. **Декомпозиция режимов приёмного тракта (`B / F / E / P / O`):**
   * `B` — однопроходное декодирование Кёттера — Варди с номинальным вычислением канальных правдоподобий ($\sigma^2 = N_0 = 1$);
   * `F` — многослойный каскад списочного декодирования ($\lambda = 3 \to 4 \to 5$) с пересчётом априорных весов символов по списку кандидатов при фиксированных параметрах канальной метрики;
   * `E` (`M1-lite`) — однопроходное декодирование с додекодерной нормировкой отсчётов на посимвольную энергетическую оценку дисперсии шума;
   * `P` — замкнутый цикл $EM$/ECM-оценивания параметров помеховой обстановки и замираний с использованием апостериорных вероятностей символов от декодера;
   * `O` — эталонный режим с подстановкой истинных параметров среды в каждом кадре.
2. **Генератор тестовых каналов со скрытыми состояниями (`src/ch2_gen.m`):**
   * гауссовский канал без памяти (`awgn`);
   * канал с одиночными ($L=1$) и марковскими группирующимися ($L=4$) импульсными помехами (`impulsive`);
   * канал с узкополосной гармонической помехой при произвольной отстройке относительно сетки тонов (`nbi`);
   * канал с коррелированными рэлеевскими замираниями (`watterson`).
3. **Расширенные инженерные тесты (`experiments/k4_*.m`, `k7_*.m`, `k8_*.m`, `docs/`):**
   * проверка монотонности целевого функционала полных данных $\Psi^{(t)}$ во внутреннем цикле покоординатной максимизации (`k4_ecm_monotone.m`);
   * проверка инвариантности оценок остаточной мощности и декодированных кодовых слов к произвольным перестановкам частотного отображения $\varphi$ (`k7_perm_invariance.m`);
   * моделирование узкополосной помехи в режиме посимвольной псевдослучайной перестройки рабочей частоты (ППРЧ) по сетке радиоканалов и испытания высокоскоростных кодов $\mathrm{RS}(31,19)$ и $\mathrm{RS}(31,25)$ (`k8_fhss_nbi.m`).

### Структура пакета

```text
.
├── reproduce_all.m          # Мастер-скрипт: сборка MEX, вывод таблиц, проверка и полный пересчёт
├── CITATION.cff             # Метаданные для цитирования программного комплекса
├── LICENSE                  # Лицензия MIT
├── docs/
│   └── supplementary_protocols_and_derivations.md  # Дополнительные выкладки и протоколы K4, K7, K8
├── src/
│   ├── rslib.m              # Арифметика GF(2^m), кодер РС, BDD, Чейз-II, интерполяция КВ, поиск корней
│   ├── kv_dec_M_mex.c       # C-MEX ускоритель интерполяции КВ и факторизации Рота–Рукенштейна (x70)
│   ├── ch2_gen.m            # Имитатор каналов M0–M3 с возвратом истинных параметров кадра
│   ├── m2_metric.m          # Вычисление логарифмических отношений правдоподобия для скалярной, строчной и столбцовой дисперсии
│   ├── m2_vhat_energy.m     # Бескодовая энергетическая оценка дисперсии по позициям и тонам
│   ├── m2_vhat_em.m         # M-шаг EM-оценивания дисперсии с вычитанием вклада полезного сигнала
│   ├── m2_decode_frame.m    # Обработка одного кодового блока в режимах B, F, E, P, O
│   ├── m2_run.m             # Пакетный прогон Монте-Карло на общих реализациях канала
│   ├── rs_channels.m        # Базовый генератор каналов
│   ├── rs_gf_matvec.m       # Умножение матрицы на вектор над GF(q)
│   ├── rs_inv_eval_matrix.m # Обращение матрицы кодирования
│   └── rs_getf.m            # Вспомогательная функция чтения полей структуры
├── experiments/
│   ├── k0_room_probe.m      # Серия K0: потери номинальной метрики (1600 кадров)
│   ├── k1_neutral.m         # Серия K1: машинная проверка тождества для внешнего сообщения и FER в АБГШ
│   ├── k2_norm.m            # Серия K2: влияние построчного масштабирования на бюджет кратностей
│   ├── k3_split.m           # Серия K3: разложение выигрыша при группирующихся импульсных помехах
│   ├── k4_ecm_monotone.m    # Серия K4: проверка неубывания функционала полных данных во внутреннем цикле ECM
│   ├── k6_m2.m              # Серия K6: обнаружение поражённого тона и FER при узкополосной помехе
│   ├── k7_perm_invariance.m # Серия K7: инвариантность к перестановке таблицы частотных тонов
│   ├── k8_fhss_nbi.m        # Серия K8: режим ППРЧ при узкополосной помехе и код RS(31,25)
│   ├── k9_watterson_m3.m    # Серия K9: отслеживание профиля мгновенного ОСШ при замираниях (класс M3)
│   └── plot_iter2_figs.m    # Построение графиков (300 dpi)
└── results/                 # Предвычисленные .mat-файлы всех серий экспериментов
```

### Запуск в среде MATLAB

Из корневого каталога репозитория выполните:

```matlab
reproduce_all('tables')   % Мгновенный вывод всех сводных таблиц из results/*.mat
reproduce_all('verify')   % Автоматическая компиляция MEX + быстрая проверка K1, K2, K4, K7 (~30 с)
reproduce_all('full')     % Полный пересчёт всех серий экспериментов K0–K9 (1000–1600 кадров на точку)
```

---

## Overview (EN)

This repository provides a self-contained MATLAB and C-MEX simulation package for iterative reception of noncoherent $M$-FSK waveforms with outer Reed–Solomon codes over $\mathrm{GF}(M)$ and expectation-maximisation ($EM$/ECM) channel parameter estimation:

> **Authors:** A. A. Malyutin, M. D. Portnichenko, A. N. Zyuzin (JSC NVP "PROTEK", Voronezh, Russia, 2026).

### Highlights

* **Zero Toolbox Dependencies & 70x C-MEX Acceleration:** Pure MATLAB reference implementation (`src/rslib.m`) paired with an optional C-MEX accelerator (`src/kv_dec_M_mex.c`) for Koetter–Vardy interpolation and Roth–Ruckenstein root finding over $\mathrm{GF}(32)$, achieving bit-exact agreement with `rslib.m` at $\sim 2\text{--}3$ ms per frame.
* **Operational Separation of Search and Information Gains:** Paired Monte Carlo evaluation across five receiver modes (`B`, `F`, `E`, `P`, `O`) on identical channel realisations, separating multiplicity reweighting at fixed channel parameters ($\Delta_{\mathrm{ext}}, \eta_{\mathrm{ext}}$) from iterative parameter estimation ($\Delta_{\mathrm{inf}}, \eta_{\mathrm{inf}}$).
* **Extended Benchmarks (`docs/supplementary_protocols_and_derivations.md`):** Includes inner-loop ECM monotonicity verification (`K4`), tone-permutation invariance tests (`K7`), frequency-hopping spread-spectrum (`FHSS`) narrowband jamming experiments (`K8`), high-rate $\mathrm{RS}(31,19)$ and $\mathrm{RS}(31,25)$ benchmarks, and correlated Rayleigh fading tracking (`K9`).
