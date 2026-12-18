# Воспроизведение выпуска 28

Рабочий каталог `echo-delay`, JDK 17 или новее. В [ZIP](../archives/echo-delay.zip) уже есть JAR. При сборке исходников из GitHub выполните `mvn package`. Для проверки байтовых сумм используйте Linux или Git Bash с окончаниями строк LF.

## Расчёт без сети

```bash
sha256sum --check INPUTS.sha256 selection.sha256
java -Xmx1g -Djava.util.concurrent.ForkJoinPool.common.parallelism=4 -jar target/echo-delay-1.0.jar
sha256sum --check CHECKSUMS.sha256
```

Для повтора только выбора есть ключ `--train`. Поисковая часть читает профили только за 1 и 3 апреля. Первый расчёт с этим ключом дал [выбранные параметры](data/frozen.csv). При полном запуске Java проверяет совпадение `results/fit.csv` с этим файлом до открытия 4 апреля. Профили 5 и 6 апреля используются только для [дополнительной проверки](RECHECK_PLAN.md). Данные для всех промежуточных таблиц сопоставляются по времени GPS.

## От исходного архива

Нужны Python 3.11+, curl, NumPy, SciPy, h5py, lalsuite, astropy, около 6 ГБ диска для HDF5 и несколько гигабайт оперативной памяти. В расчёте использованы Python 3.12, NumPy 2.3.5, SciPy 1.17.0, h5py 3.16.0 и LALSuite 8.0.2. Ни один новый ряд не строится из старых 125-миллисекундных усреднений.

```bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
python checks/fetch_gw.py ../raw28
(cd ../raw28 && md5sum --check ../echo-delay/data/official.md5)
python checks/extract.py ../raw28
python checks/extract.py ../raw28 --fresh
python checks/extract.py ../raw28 --repeat
sha256sum --check INPUTS.sha256
```

Адреса первых 18 файлов и SHA-256 взяты из [выпуска 27](../echo-common/data/files.csv). Для них дополнительно проверены [официальные суммы GWOSC](https://gwosc.org/archive/md5/O3a_4KHZ_R1/strain-hdf.txt). Для первых 12 дополнительных файлов проверены MD5 того же каталога, [сохранённые до проверки](data/recheck.csv). При ошибке основного архива загрузчик обращается к [OSDF](https://gwosc.org/osdf/). Каталог HDF5 `https://gwosc.org/archive/links/O3a_4KHZ_R1/H1/1238457618/1239062418/json/` и аналогичные ссылки для L1, V1 использованы с правилом отбора из дополнения.

На другой версии библиотеки БПФ округление может изменить младшие биты. Для проверки математического результата можно сохранить исходные таблицы проекта в отдельной копии и выполнить сравнение с допуском.

## Независимые проверки

```bash
python checks/verify_lags.py ../raw28 --all
python checks/verify_lags.py ../raw28 --fresh
python checks/check_search.py data --test --compare results/scores.csv --map results/map.csv
python checks/check_fresh.py
python checks/check_geometry.py --stride 256 --fs 1024 --beta 0.5 > ../geometry28.csv
python checks/check_catalogs.py data/files.csv ../cache28 --centres ../centres28.csv > ../catalog28.csv
python checks/check_catalogs.py data/recheck.csv ../cache28 > ../catalog28-extra.csv
```

`verify_lags.py` сохраняет полную частоту дискретизации до взятия модуля, использует другой способ расчёта взаимных корреляций и сравнивает часть лагов с прямыми скалярными произведениями. `check_search.py` сверяет обе карты целиком и два зафиксированных варианта. Другой генератор случайных чисел даёт p = 0,617 для поиска и 0,56515 для переноса. Разность p между реализациями согласуется с конечным числом повторений. `check_geometry.py` сверяет углы вращения с LALSuite и IERS-B. Каталоги со временем обновляются. Зафиксированные версии можно сравнить по полям SHA-256 в таблицах.

## Формат

- В `epochs.csv` и `fresh_epochs.csv` перечислены непустые отрезки по 256 с. В колонке `included` через вертикальную черту даны начала годных блоков по 32 с. Каждый даёт 30 с для анализа.
- В `lag.bin` и `fresh_lag.bin` числа float32 big-endian. Порядок осей — строка отрезка, пара HL/HV/LV, сдвиг на 0…29 с и смещение от −60 до +60 при частоте 1024 Гц. Хранятся суммы корреляций блоков. У первого файла базовая маска, у второго расширенная.
- У `controls.bin` оси — отрезок, пять вариантов, три пары, 121 задержка без секундного сдвига. Варианты по порядку — полная полоса, расширенная маска, небесная добавка 0,15, небесная добавка 0,05, земная добавка 0,15. В `fresh_controls.bin` один вариант с основной маской.
- `map.csv` содержит 12 288 оценок по первым двум дням. `speed.csv` и `fit.csv` дают максимумы отдельно по скоростям и по полному набору. `scores.csv` показывает выбор каждой модели и перенос без подгонки. В `fixed_mask.csv` при смене маски сохраняется исходный вектор. `prediction.csv` содержит предсказанные задержки и наблюдаемые корреляции. `lags.csv` показывает профиль в фиксированных земных задержках.
- В `selection.csv`, `transfer.csv` и `recheck_test.csv` даны статистики, числа повторений и превышений, односторонние p и квантили фона. Квантили характеризуют фон, не доверительные интервалы направления или скорости. `recheck.csv` в каталоге результатов содержит парные оценки на новых днях.

Код и расчёты принадлежат этому проекту. Использованы данные Gravitational Wave Open Science Center, сервиса LIGO Scientific Collaboration, Virgo Collaboration и KAGRA. [Публикация O3](https://doi.org/10.3847/1538-4365/acdc9f).

## Финальный повтор и дополнительные наборы

Загрузчик проверяет все 42 исходных файла. Для 24 апрельских файлов двух дополнительных наборов применяются MD5 из манифестов. После `extract.py --fresh` выполните также команду с `--repeat` перед сверкой INPUTS. В итоговой проверке считываются только соседние с прогнозом отсчёты, чтобы не искать новое направление. В файлах `repeat_lag.bin` и `repeat_controls.bin` последняя размерность равна двум. Пары индексов для HL, HV и LV — (−2, −1), (21, 22) и (22, 23). Расширенная маска хранит все 30 сдвигов, основная только нулевой. Формат остальных осей такой же, как в файлах fresh. Таблицы `repeat.csv`, `repeat_quantiles.csv` и `repeat_test.csv` относятся только к 7–8 апреля.

```bash
python checks/verify_lags.py ../raw28 --repeat
python checks/check_fresh.py --repeat
python checks/check_catalogs.py data/repeat.csv ../cache28 > ../catalog28-repeat.csv
```
