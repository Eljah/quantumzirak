# Как повторить выпуск 29

Команды рассчитаны на Linux или Git Bash. Начните в каталоге `echo-pair`. В [ZIP](../archives/echo-pair.zip) включён готовый JAR. При работе из исходников в GitHub соберите его командой `mvn package` (JDK 17 или новее, Maven 3.9). Файлы должны сохранять окончания строк LF.

## Без обращения к архивам

```bash
sha256sum --check INPUTS.sha256
java -Xmx1g -jar target/echo-pair-1.0.jar
sha256sum --check CHECKSUMS.sha256
```

Первый файл сумм проверяет данные, второй — содержимое `results/`. Входы в `data/` уже содержат результаты обработки сигналов. В `environment/` лежат измерения служебных каналов, в `timing/` отдельная таблица спектральной когерентности. Java-код читает профили сдвигов и таблицы корреляций, проверяет состав блоков и заново рассчитывает все статистические сводки в `results/`. Параметр `--history` позволяет проверить только два старых апрельских коэффициента. Вывод этого режима не содержит новой проверки.

Для дополнительной локальной проверки с помощью NumPy и SciPy можно запустить `python checks/tables.py`. Она проверяет группировку, оценку разброса с исключением дат, сравнения с мониторами и совпадение числа блоков с независимым расчётом спектральной когерентности.

## От исходных файлов GWOSC

Нужны Python 3.11+, curl, NumPy, SciPy и h5py. Для 60 новых HDF5 предусмотрите около 8 ГБ диска. Для получения заново всех исходников выпуска 28 потребуется дополнительно около 6 ГБ. В архив ZIP сырые HDF5 и GWF не входят.

```bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
mkdir -p ../check29
python checks/select_files.py ../check29/lists > ../check29/files.csv
cmp data/files.csv ../check29/files.csv
python checks/catalogs.py ../check29/catalogs > ../check29/catalogs.csv
python checks/fetch.py ../raw29
python checks/extract.py ../raw29 ../check29
cmp data/quality.csv ../check29/quality.csv
cmp data/epochs.csv ../check29/epochs.csv
python checks/verify.py ../raw29
(cd timing && python duotone.py ../../raw29 ../../check29/duotone.csv)
```

Каталоги событий могут пополняться. Для привязки к версии указаны адреса и SHA-256 ответов на момент анализа. Список отобранных файлов и MD5 зафиксирован [до расчёта](https://github.com/Eljah/quantumzirak/commit/beae82b6bc7fcfc03e6e45343fef0a31dee2f842). Загрузчик пробует зеркала OSDF и GWOSC, проверяет контрольные суммы. Файлы с неверными суммами не анализируются.

[Независимая проверка](checks/verify.py) вычисляет огибающую через SciPy и корреляции прямым скалярным произведением с интерполяцией отсчётов L1. Сверяет каждую из трёх корреляций в блоке и все 90 чисел каждого отрезка 256 с с допуском 10⁻¹², знак искусственной задержки, повторы Java и независимые случайные сдвиги PCG64. При одинаковых входах Java должна давать те же таблицы. При повторном вычислении исходных БПФ на иной платформе могут отличаться последние разряды.

Для воспроизведения апрельской части нужны [соседний модуль](../echo-delay/) и его исходные записи. Если они уже имеются, пропустите первую строку.

```bash
(cd ../echo-delay && python checks/fetch_gw.py ../raw28)
python checks/extract.py ../raw28 ../check29 --history ../echo-delay/data
cmp data/april_epochs.csv ../check29/april_epochs.csv
```

Для [вспомогательных каналов](environment/ENVIRONMENT.md) дополнительно нужны LALSuite и описанные там зависимости. [Расчёт DuoTone](timing/README.md) использует те же новые файлы, что и основная проверка. Для полной пересборки на своих данных скопируйте модуль в отдельный каталог, замените в копии только регенерированные одноимённые файлы и повторите команду Java. Для построения PDF из корня репозитория используйте `python methods/figures/echo-pair.py` с ReportLab, Noto Sans и DejaVu Sans.
