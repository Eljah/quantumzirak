# От первичных данных до таблиц

Это дополнительные материалы к четырём выпускам. Обычный повторный запуск Java использует готовые таблицы из каталогов `data` и не требует этих инструментов. Для проверки оцифровки удобнее работать в отдельном каталоге.

## ЯМР и корреляторы

- [digitize_study.py](digitize/digitize_study.py) выделяет маркеры рисунков первого выпуска. Из [описания источников](../echo-study/README.md) нужны PDF Domínguez, Krojanski и Mi в каталоге `docs` под именами `d21.pdf`, `k06.pdf` и `mi.pdf`. JPEG `docs/symi.jpeg` берётся из копии Mi с xref 410. Скрипт записывает CSV в существующий каталог `echo-study/data`. Используются PyMuPDF 1.26.6, NumPy, SciPy и Pillow.
- [digitize_s8.py](digitize/digitize_s8.py) восстанавливает рис. S8 из [работы Li с соавторами](https://arxiv.org/pdf/2506.19915v3). Запуск `python digitize_s8.py li.pdf` с PyMuPDF 1.26.6 создаёт s8.csv и s8audit.csv. Первая таблица совпадает с `echo-next/data/li.csv`, вторая — с распакованной `li_audit.csv.gz`.
- Для части ранних работ уже сохранены исходные точки графиков. Правила их пересчёта, единицы и ограничения описаны в README каждого выпуска.

## Helios

[Программа на Java](helios/ExtractHelios.java) сохраняет промежуточные результаты [эксперимента Quantinuum](https://github.com/Quantinuum/Helios-paper-data/tree/a103fe6d33d2c621348e7383f534c1c93fd1666d/data). Четыре исходных файла перечислены в [описании выпуска 2](../echo-next/README.md). В корне проекта команда `java methods/helios/ExtractHelios.java raw out` формирует четыре таблицы.

- [helios_shots.csv.gz](helios/helios_shots.csv.gz) содержит 17 000 пар идеальных и прочитанных 98-битовых строк, а [helios_counts.csv](helios/helios_counts.csv) содержит сводку по каждой схеме. Для каждой из 17 000 пар число различающихся битов сверено с `echo-next/data/distances.csv`.
- Две другие таблицы `helios_costs.csv` и `helios_rb.csv` находятся в `echo-next/data`. В основном модуле `Prepare.java` сразу вычисляет расстояния Хэмминга из исходных данных.

## Вёрстка отчётов

В [figures](figures/) сохранены исходники PDF. Запуск из корня проекта, например `python methods/figures/echo-xeb.py`, записывает отчёт в каталог `reports`. Нужны ReportLab, шрифты Noto Sans и DejaVu Sans в каталогах, указанных в начале скриптов. Для исходных выпусков часть чисел и подписей зафиксирована в макете. После изменения исходных таблиц их следует сверить. Проверка SHA-256 в корне относится к численным таблицам. Время создания и служебные поля PDF могут различаться.
