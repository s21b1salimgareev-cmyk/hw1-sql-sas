# Домашняя работа №1: Проектирование и анализ базы данных GTEx (PostgreSQL)

Репозиторий содержит решение Домашнего задания №1 по курсу **«Проектирование, построение и анализ баз данных»**. В рамках проекта спроектирована и реализована реляционная база данных в 3-й нормальной форме (3NF) на базе СУБД **PostgreSQL** для хранения и комплексного анализа данных экспрессии генов из проекта **GTEx v8**.

---

## 📁 Структура проекта `homework_1/`

```text
homework_1/
├── README.md               # Документация и пошаговые инструкции
├── docker-compose.yml      # Конфигурация Docker Compose (PostgreSQL + pgAdmin)
├── schema.sql              # DDL-скрипт создания таблиц 3NF, ключей и индексов
├── queries.sql             # 7 аналитических SQL-запросов (агрегаты, оконные функции, JOIN)
├── load_data.py            # Потоковый пакетный ETL-скрипт загрузки данных GTEx
├── analysis.py             # Python-скрипт статистического анализа и визуализации
└── report/
    ├── er_diagram.png      # ER-диаграмма реляционной схемы базы данных
    └── figures/            # Сгенерированные аналитические графики (распределения, PCA, Heatmap)
```

---

## 📥 1. Инструкция по получению данных GTEx v8

Для запуска ETL-процесса скачайте 4 общедоступных файла данных GTEx v8 с официального портала [GTEx Portal](https://gtexportal.org/home/downloads/adult-gtex/bulk_tissue_expression) или через `wget`/`curl`:

1. **Матрица экспрессии генов (TPM)**:
   ```bash
   wget https://storage.googleapis.com/gtex_analysis_v8/rna_seq_data/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz
   ```
2. **Матрица прочтений генов (Read Counts)**:
   ```bash
   wget https://storage.googleapis.com/gtex_analysis_v8/rna_seq_data/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz
   ```
3. **Метаданные образцов**:
   ```bash
   wget https://storage.googleapis.com/gtex_analysis_v8/annotations/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt
   ```
4. **Метаданные доноров (фенотипы)**:
   ```bash
   wget https://storage.googleapis.com/gtex_analysis_v8/annotations/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt
   ```

 Поместите все четыре файла в папку `homework_1/`.

---

## 🚀 2. Запуск PostgreSQL через Docker Compose

Для развертывания базы данных необходим установленный **Docker Desktop**.

1. Перейдите в каталог проекта:
   ```bash
   cd homework_1
   ```
2. Запустите контейнеры PostgreSQL 16 и pgAdmin в фоновом режиме:
   ```bash
   docker compose up -d
   ```
3. Убедитесь, что контейнеры успешно запущены:
   ```bash
   docker compose ps
   ```
   *Веб-интерфейс pgAdmin доступен по адресу: `http://localhost:8080` (логин: `admin@admin.com`, пароль: `admin`).*

---

## 🛠️ 3. Создание схемы базы данных (`schema.sql`)

Схема спроектирована в **3-й нормальной форме (3NF)** и включает 6 таблиц: `donors`, `tissues`, `platforms`, `samples`, `genes`, `expression`.

Выполните скрипт создания таблиц, ограничений и B-tree индексов:
```bash
docker exec -i gtex_postgres psql -U gtex_user -d gtex_db < schema.sql
```

---

## 🔄 4. Загрузка данных (`load_data.py`)

Скрипт `load_data.py` осуществляет потоковое ETL-преобразование широких матриц GCT в длинный реляционный формат и пакетную вставку с помощью `psycopg2.extras.execute_values`.

### Быстрая проверка (на 1000 генах):
```bash
python load_data.py \
  --sample-meta GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt \
  --donor-meta GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt \
  --tpm GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz \
  --counts GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz \
  --limit-genes 1000
```

### Полная загрузкавсех данных:
```bash
python load_data.py \
  --sample-meta GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt \
  --donor-meta GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt \
  --tpm GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz \
  --counts GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz \
  --gene-chunk 500
```

---

## 📊 5. Выполнение аналитических SQL-запросов (`queries.sql`)

Файл `queries.sql` содержит 7 сложных аналитических запросов (агрегации, оконные функции `DENSE_RANK()`, `PERCENTILE_CONT`, тканеспецифичные индексы).

Для выполнения всех запросов в PostgreSQL запустите:
```bash
docker exec -i gtex_postgres psql -U gtex_user -d gtex_db < queries.sql
```

---

## 📈 6. Выполнение анализа и визуализация (`analysis.py`)

Скрипт `analysis.py` извлекает сохраненные данные из PostgreSQL и строит графики анализа экспрессии генов:
```bash
python analysis.py
```
Все сгенерированные рисунки автоматически сохраняются в папку `report/figures/`:
* `tpm_distribution.png` — Распределение уровня экспрессии (log10 TPM).
* `expression_heatmap.png` — Тепловая карта экспрессии топ-генов по тканям.
* `tissue_pca.png` — Метод главных компонент (PCA) по тканям образцов.
