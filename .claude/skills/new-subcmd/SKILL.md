---
name: new-subcmd
description: mdtbxに新しいargparseサブコマンドを追加する
---

# new-subcmd

## 1. 必要かどうかを決める

既存command、GROMACS、環境内のlibrary(MDTraj, MDAnalysis, pymbar, deeptime等)を
agentが直接使えば済むなら、commandは作らず`src/mdtbx/skills/`のskillに手順を書く。
commandにするのは、間違えやすく、間違いに気づきにくい処理だけ。

名前、入出力、単位、選択構文が決まらなければユーザーに確認する。

## 2. moduleを置く

`${CLAUDE_SKILL_DIR}/template.py`を元に、次のどれかへ作る。
`cli.py`が`add_subcmd`を持つmoduleを自動登録するので、`cli.py`は変更しない。

- `src/mdtbx/build/`: 系構築
- `src/mdtbx/trajectory/`: 軌跡処理
- `src/mdtbx/analysis/`: 自由エネルギー
- `src/mdtbx/cv/`: collective variable
- `src/mdtbx/utils/`: その他

守ること:

- `run()`は出力fileと単位を含むdictを返す(`--json`の内容になる)
- 入力の誤りは`ValueError`か`FileNotFoundError`。0原子の選択もerrorにする
- 外部toolは`..utils.proc.run_cmd`で実行する
- 失敗時に途中の出力を完成品として残さない

## 3. testと文書

- `tests/test_<category>/test_<name>.py`: 正しい値が分かる入力と、壊れた入力
- `docs/reference/`の該当pageに`:start_command:`の項目を追加する(testが確認する)
- 使う場面を対応するskillに書く

## 4. 確認

```bash
pixi run r
pixi run test
```
