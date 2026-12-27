# Reporting protocol

Follow the [MolSysSuite reporting protocol](https://git.uibcdf.org/MolI/MolSysSuite/src/commit/934d3b2ef2c6f9b91b2a41e992d417c671a1f390/devguide/reporting_protocol.md)
and the [MolI Git operations guide](https://git.uibcdf.org/MolI/MolI-git/src/branch/main/MOLI_GIT_GUIDE.md).
Use the [ProteinMT tracker](https://git.uibcdf.org/MolI/proteinmt/issues)
for component work and full issue URLs across repositories. A shared rule or
membership decision belongs to [MolSysSuite](https://git.uibcdf.org/MolI/MolSysSuite/issues).
Use the owner's issue and linked PR route for cross-component contributions.

Agents must obtain explicit permission from Diego Prada Gracia or Liliana
Marisol Moreno Vargas before publishing an external issue or pull request,
including a remote draft, under the
[external publication rule](../MOLSYSSUITE_GUIDE.md#human-approval-for-external-issues-and-pull-requests).
Without permission keep the finding internal.

This planning repository holds a charter, design documents and a dated study.
The roadmap is an inventory of proposed work. Track each independently
closable implementation or defect with its own issue. Link the affected
contract, reproduction, expected observation and limitations. Preserve
negative evidence. When an outcome is settled, name its revision, regression
test or durable rule and remaining limitations on its issue.

## Local reports

The [admission decision](https://git.uibcdf.org/MolI/MolSysSuite/src/commit/934d3b2ef2c6f9b91b2a41e992d417c671a1f390/devguide/rollouts/component_admissions_20261227.md#proteinmt)
registers ProteinMT as an active, incubating primary scientific component.
The [official starter](https://git.uibcdf.org/MolI/MolSysSuite/src/commit/934d3b2ef2c6f9b91b2a41e992d417c671a1f390/devguide/new_component_starter_kit.md)
provided the queues, template and checks using `policy-v1.6.0` and
[admission 20166aa](https://git.uibcdf.org/MolI/MolSysSuite/src/commit/20166aa343637df56fb214ebada4d941edb8f626/suite.toml).
Package support, scientific qualification and distribution remain separate
owner reviews under [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1).

Start from the [report template](templates/report.md). Replace its example
URL with the full Forgejo URL of the issue in this repository. Place a report
in [pending bugs](pending_bugs/README.md) or [pending proposals](pending_proposals/README.md).
Each report needs its own issue. Keep dated studies and planning documents
in place. On closure, record the decision, date and durable guard or policy,
move the report to the [archive](archive/README.md) and synchronize the issue.
Preserve historical evidence and append dated corrections.

Run these checks from the repository root after a report changes.

```bash
python devtools/devguide_index.py
python devtools/devguide_index.py --check
python -m pytest --receptor=llm tests/test_reporting_protocol.py
```
