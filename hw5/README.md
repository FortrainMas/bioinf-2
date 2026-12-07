# Домашнее задание № 5. Предсказание и сравнение структур белка

**Шебанов Иван Владимирович, группа 23213**

## Результат

Предсказания OpenFold и OmegaFold совпали слабо. Метод jFATCAT-rigid сопоставил **51 из 100 остатков**. RMSD составил **9,54 Å**, TM-score — **0,12**. На наложении видны расхождения в петлях и на концах цепи.

## Что сделал

Предсказал структуру одной аминокислотной последовательности в двух ноутбуках Google Colab. Для запуска OpenFold адаптировал установку зависимостей, а AMBER-релаксацию выполнил на CPU. Сравнил цепи A методом jFATCAT-rigid в [RCSB PDB](https://www.rcsb.org/alignment). Наложенные структуры открыл в PyMOL и раскрасил в два цвета.

```fasta
>assignment_5_protein

MGCTPSHSDLVNSVAKSGIQFLKKPKAIRPGCQGGSERGSIPLLVKNSTCYDAGEGLAEEQPSPRRNQTTAKGLCQLMGDPASGKRKDMEGLIPGTKTSS
```

## Файлы

- OpenFold — [выполненный ноутбук](notebooks/openfold.ipynb) и [предсказание PDB](notebooks/openfold_relaxed.pdb).
- OmegaFold — [выполненный ноутбук](notebooks/omegafold.ipynb) и [предсказание PDB](notebooks/omegafold_5643b.pdb).
- Выгрузка RCSB — [наложенные структуры mmCIF](alignment/structures_2026-12-7-20-28-32/), [выравнивание FASTA](alignment/sequence_alignment_2026-12-7-20-28-32.fasta) и [матрицы преобразования](alignment/transformation_matrices_2026-12-7-20-28-32.json).
- [Сессия PyMOL](pymol/alignment_relaxed.pse).

## Скриншоты

**Таблица выравнивания в RCSB PDB**

![Результат jFATCAT-rigid в RCSB PDB](alignment/screenshot.png)

**Наложение в PyMOL** — OpenFold оранжевый, OmegaFold синий.

![Наложение OpenFold и OmegaFold в PyMOL](pymol/image.png)
