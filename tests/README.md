# Tests

KEKCCでは既存のConda環境を使用する。テストのために実データの較正、実SSH鍵の解除、Slackへの送信を行わない。

## Python tests

```sh
conda activate work
python3 -m unittest discover -s tests -v
```

この入口は通常のPythonテストを列挙する。外部依存が必要なtestはskip理由を表示するため、結果は実行数・失敗・error・skipを分けて記録する。全suite成功を確認せず、重点テストの成功だけから全件成功とは書かない。

#39の追加fixture確認は、次の3ファイルを対象とする。

```sh
python3 -m unittest discover -s tests -p 'test_bht_tot_median.py' -v
python3 -m unittest discover -s tests -p 'test_decode_input_changes.py' -v
python3 -m unittest discover -s tests -p 'test_slack_bot_ownership_loss.py' -v
```

BHTの保存・再読込テストは同じmock source identityを使い、実group ROOTへfallbackしない。decodeのlocal経路はkey preflightの結果を明示mockする。鍵がない場合の製品動作はlocal_key_preflight専用テストで検証する。heartbeat終了確認は開始時に取得したthread handleをjoinし、終了後のthread一覧検索に依存しない。

## ROOT / compiled tests

test_hodo_output_run.pyは小さなC++ helperをROOTでコンパイルする。root-configが見つからない環境ではclassを明示skipする。ROOT必須の検証ではROOTを有効にし、このclassがskipなしで実行されたことを確認する。

```sh
python3 -m unittest discover -s tests -p 'test_hodo_output_run.py' -v
```

producer/fitterのcompiled統合テストは、各tests配下のCMake設定で隔離buildを作り、対応スクリプトに--build-dirを渡す。通常のdiscoverでbuild_dir未指定のclassをskipしても、compiled検証が完了したことにはならない。

- BLC TDC出力: tests/blc_tdc_output/README.md
- BLC drift半面・借用: tests/blc_drift_output/README.md
- DC TDC fitter: tests/dc_tdc_fit/
- 中央値の不確かさ: tests/median_uncertainty/

ROOT入力・PDF・parameter出力とbuildはサーバーの案件別tmpに置き、本番のparamやQAに書き込む実行ファイルをテスト用に使わない。
