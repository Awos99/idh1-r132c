# data/raw/clinicaltrials

**What.** ClinicalTrials.gov records for the stage 04 top 100, one JSON per
compound. Each file carries the exact query, how many studies the query
returned, how many of those named the molecule in their own intervention
list, and the full record of every confirmed study classified
`StdAge: CHILD`, plus posted baseline characteristics where they exist.

**Whence.** https://clinicaltrials.gov/api/v2/studies

**Under what terms.** ClinicalTrials.gov terms and conditions. The records
are US Government work; the data is submitted by study sponsors, who are
responsible for its accuracy.

**By which script.** `pipeline/05_safety/05_fetch_trials.py`, parameters in
`config/safety.yaml`, names from `04_fetch_names.py`.

**What is deliberately NOT stored.** Studies the query returned but whose
intervention list does not name the molecule. 75 of methyldopa's 92 matches
were levodopa and carbidopa trials reached by concept expansion; they are
counted in `rejected` and discarded, because keeping them in the raw tier
would invite their reuse as if they were exposure data.

**Why these files are never refreshed in place.** The registry grows
continuously, so a count of paediatric studies is true only on its
retrieval date.

## Re-retrieval record

**2026-11-28 (one file refreshed in place, eight files added).** The
immutability rule above was deliberately broken once for `CHEMBL41.json`
(fluoxetine): the original retrieval admitted Hungarian influenza vaccine
trials whose intervention name ("Fluval") collided with a fluoxetine trade
synonym. After updating `05_fetch_trials.py` to exclude `BIOLOGICAL` and
vaccine interventions from small-molecule confirmation, `CHEMBL41.json` was
overwritten in place with `--only FLUOXETINE --force`. Because `data/raw/` is
untracked, the superseded raw JSON is no longer on disk; its original SHA-256
digest is preserved below:

| file | superseded sha256 | refreshed sha256 | reason |
|---|---|---|---|
| `CHEMBL41.json` | `346c91889dbd3d27948b8016f6cf51036105b7142aac9a7787596f9243d1733c` | `f2fd8ecbcca074c60d0d69ef227c27299a8cef078eb2659a447a7b89b51b68df` | purged `BIOLOGICAL` / influenza vaccine ("Fluval") trade-name collisions from confirmed small-molecule studies |

On the same date, eight new files (`CHEMBL1093.json`, `CHEMBL1109.json`,
`CHEMBL1200473.json`, `CHEMBL1221.json`, `CHEMBL1466.json`,
`CHEMBL4297403.json`, `CHEMBL607400.json`, `CHEMBL865.json`) were fetched for
compounds entering the top 100 under `contact_heavy_atoms_only: true`. The
eight superseded top-100 files remain on disk and in the hash table below.

| file | sha256 |
|---|---|
| `CHEMBL1004.json` | 4f3a616802981c47b3146193c531139e543a8cc88709e0b71bc0b5a9cdaf7589 |
| `CHEMBL1005.json` | 7af051d62a3eaefb4d6d7e88761a6922f5cf1cd637d1fb54978402d8e08c394e |
| `CHEMBL1014.json` | dd3ae73bb88daeac541352e0df27d820d54ab1cedebf283b31954a7c83ccb5f1 |
| `CHEMBL1021.json` | d95f838fbdc39ef0b53313befde22e4f06eb4eaf14685d00013c9173c334165d |
| `CHEMBL1079.json` | caf8f22b673a2253e8367c01a5aa6cccbb5b2ec0d9f19cfa14c0e4d130a5baca |
| `CHEMBL1085.json` | 330214d6d47d1c5bc492d59b034fa43587b93033104b1be91c8cc7ba329211af |
| `CHEMBL1093.json` | 3e7ff178a8b0dcd24a96ee07146977ea6f0895235e3652bb7b2582d1e5c0805e |
| `CHEMBL1094636.json` | 082e0e0cf8150a5d254757246dcb6e20343e81eaff903810402c30d3ae8ec34e |
| `CHEMBL1107.json` | aeb4fab6c366e16f442041d00d0ae0fcaa478aa94d2f27aed39c4b5a7bdb8177 |
| `CHEMBL1109.json` | 06ca2df66c4ee8238041275a18d35f011b32a4c1d1442c189898ea39f2f48491 |
| `CHEMBL111.json` | eb92fddee13881090c948a4294310157cb22dfa2b7205756d564657308cfd0fd |
| `CHEMBL1111.json` | 75bc650e03bf7c0c8f762d6246f973afad9f0599d5293128ad331c2520d219ba |
| `CHEMBL1138.json` | e1010d71a672316eb6211df6361800c07fed0d4958910fd395537cd0bef829cf |
| `CHEMBL116.json` | 4efe8c026c5c4374a200b2f520a1572d06268b47289baba1e099623e1f6ef3dd |
| `CHEMBL1163.json` | 8ddd71829ff55b1ab525528a04202cddf49ba7d835bc53aa0a7ba2bc9ff1dcc2 |
| `CHEMBL1172.json` | 016d8fcb4723fc6198b9e231cb0d0e5c13387d5da5611f9d310803a6fb910f95 |
| `CHEMBL118.json` | ca97952229eafd34a442b8cd15bf8781d47fa78ef1d680e75965ed148f5e9d7f |
| `CHEMBL1199324.json` | f827baa0949644e1424a09b63ae7355a50f834d458a9b7af8629d20466c34e21 |
| `CHEMBL1200432.json` | cc2df2e1dc8a60ff86d4d359c063ee1f1b04fb248dbb12adf7861b6cfd1060a8 |
| `CHEMBL1200438.json` | 4c807a7db610a7e0741514aa4b162d66faf3c897cd2047614f8982b3e2e935ff |
| `CHEMBL1200454.json` | 48c7c8e33593967d87df9fa79d3041cf5bccdc0695f7f90b856a22b5cda51fd2 |
| `CHEMBL1200470.json` | fbb0b29db5cff909a90afa44c0310fb6fa3a988c2c14eb06a234c331710b3430 |
| `CHEMBL1200473.json` | 6071c2159a68e0928ee33275d22114716643a20eee8a9f2e769384dee8a86bdd |
| `CHEMBL1200725.json` | 3e90f7f91c6630e14c27d38c3a3751c67d7ced7be0b9f2d852f79a834b9fa780 |
| `CHEMBL1200967.json` | 54fde7c50799bfd6daadc31e455ef33f267880b6564218d50502a0367b4caf76 |
| `CHEMBL1200986.json` | 78ca294ad3d6768092af0f520c9e2349cc8e377f989bd3dcc577c5c6640eb841 |
| `CHEMBL1201027.json` | 83df225612cc29cd04dd5ac1d792bdd240a260e2caeb7dd7046869982941daa6 |
| `CHEMBL1201168.json` | 3db7d03a59a18d69bc07cd159536b64ae98c7d7ddea040a20fa07651e4da2f23 |
| `CHEMBL1201772.json` | 161a7328c456deeb117b58546d4e466fa53d345d40436cfbef46b947900916f4 |
| `CHEMBL1221.json` | f7a130c647dbd7af49a8906adf697ead72ed7c6d009f7c96626909123e90ee44 |
| `CHEMBL1237132.json` | 9f651ec1861e7f6f7b60115f047baaa02a157bcf82c25e4388943a9361ac40df |
| `CHEMBL1239.json` | 11997ee74f8ac37db8dc6f56eefa3a0ee5f7cab89fbfb49633c4dacf31c8cb1a |
| `CHEMBL1243.json` | d5ee0450831206a19252084c6bdda0e3be0d2f55daabe95443d376b68862c73e |
| `CHEMBL1256841.json` | 652fb50e4825a64549b0533c8219599193c6c831fb1e797443cbd486d18aa5af |
| `CHEMBL1262.json` | 29dbb14c8caf8e7fbf771587975ebe0f20fb322222776fb0cd86a0fc96aeeca5 |
| `CHEMBL12713.json` | 18a79c39e5a9d4b1946797e5f77a6aa0d78697776404d5e042020f65c91fd359 |
| `CHEMBL1289.json` | d8a1adcec08d20edb90d8619721b0e2b8875db45760ec1a621a816dc4ab2eb2a |
| `CHEMBL1295.json` | 024e243e915f3d62863fb310682b01dca5577c0a5b0dd08ea1a49c06f73a8f22 |
| `CHEMBL1323.json` | 909de81a5c851817b97024de3b36477a4adefb3b19ae534c71d3cd9db8bcf962 |
| `CHEMBL1336.json` | 8e0d082601287ff8a1ac35ca6272611bd634bd9103cb0b0a80e46236d6bc4bd5 |
| `CHEMBL13376.json` | 587edf161d1967f73ca1e1680647ded125f744b354de7f641b41de80f2f97f9d |
| `CHEMBL1349.json` | e2ec5f04ad55e28c222d9dd95f7383e2468a1e2f470f3e1ff05106c0d3fb1b71 |
| `CHEMBL1377.json` | 031bb68a438d287a7e8d2b28a13f4345b01723d760c953e6b025814ac01c07db |
| `CHEMBL141305.json` | b37f196930c6d56f411a01c950da31624df64d2899b2a96adfe623d8419798a1 |
| `CHEMBL1422.json` | bcae727acc4eae79f4eead85a46c469c9417050626dff24f01866f0ee3daba69 |
| `CHEMBL1423.json` | eafeafc4d8ef24d809f95c97466ee53d857845405ae6c5f7c6cfd6c4d14ec756 |
| `CHEMBL146095.json` | 6dec5cb860476a64d8f5889c62cf8c3806fef7f7b4089e3e2aa59ad7556849b6 |
| `CHEMBL1466.json` | 5727fd30384fc6ca980c0571d9d1c1feca670c73842f18b497f47efdcfebdf03 |
| `CHEMBL1471.json` | 3333a29162da2fe3db6db11300268089748f8aa435a5bc698e89c3d37d777575 |
| `CHEMBL1480.json` | 61ff6fadf409a3fff1385d4e57db8c7043062ef17a3f8f020ff1caacc0035462 |
| `CHEMBL1484.json` | aa1873a83f6447ae437be0333ec22277f3dff2bda152a36cb727dde00acd6a2d |
| `CHEMBL1491.json` | 0dbdf1ae47586bf7bd49d0bacfb3ccd9e38ceb2096daae08a6826d83b8c98b1c |
| `CHEMBL1502.json` | 98de85ae13db5d863ddc6e6e11d340592751921a43fa5a6a07800b60489b3d78 |
| `CHEMBL1503.json` | a39e5cc6f2feb1c8b4da043ca1b11a21073bd7e55a02afe6f1e99062bad34eb2 |
| `CHEMBL1519.json` | 996749d69216931b41efc8dbabd236a91b35963d203e0a15274fe21cbaee32ad |
| `CHEMBL1571863.json` | c1403f553321e52a8baff6f8b3e28df352be7df3734203e72d09258bdb358b4d |
| `CHEMBL1623.json` | 7d34f245bdc2f672193355fa2e6b6ebd5fb5145642a31319cb509e6fe4e69b6c |
| `CHEMBL1626.json` | cb33cc3560227f6705582b32edc91209c5bc45c6440a58ed96578bfc9fb7a916 |
| `CHEMBL163.json` | 7069ffbbe81e96605cf8655385900eb9108a3b9e51d2bce1d6370f4e32622ad5 |
| `CHEMBL1651990.json` | dee3c76e3f422187b5b0e99159c2ece877c032558c3ac57a23e5d02921a7a7cc |
| `CHEMBL1664.json` | 2790755f3779ae6784e86220d746ac4b5f6bdb84ce9c8117d8f7caec3fffa2b3 |
| `CHEMBL1697686.json` | 4e727b9ae338f09209a6e0863a0b7f09a9ce088f61112b015ec36bfebadd7023 |
| `CHEMBL17.json` | fa0da1763e9c8d0c8b6d31f8c8fcc02ae98eca783b7a5d6c5f3f3684c7135f9d |
| `CHEMBL170988.json` | 6ecc053b967e701ffb70d5b59db5ed937a156a638656a19a0e30cdf905577cb8 |
| `CHEMBL1714574.json` | ab08edc171318301a2feab4fd18f8c5613c28b03ff1fda3ee4ca4efba7f797a6 |
| `CHEMBL1720.json` | 70d14758a4ba017d8fbb07ef179de737a96db5e71ca500d538e4ffd0b67b6765 |
| `CHEMBL1770248.json` | adfbaa9cb606e4387e3ce8b165d82acf2c197be7e19192d04e7561c477fa2bcc |
| `CHEMBL1773.json` | d2855e93ebb41fead113309d09035679e1f5d740af95b1b288e63353d3ff1ddf |
| `CHEMBL1800159.json` | 567f0ce837b5f571a22dd93bc52e005c7870db42f378297e28f31c65a816f589 |
| `CHEMBL1801800.json` | a3e697b2ce2016f908de4a469cbdcf49d4209c64d9e33b0aae8e435206f41348 |
| `CHEMBL1808388.json` | 3b621401434ded935b50ae08fc5999fe5d7d97731a4f0353aea318f6785489d3 |
| `CHEMBL187709.json` | fb254fcab2867ef481305c7e4367cd41fa5d05aaa08907d9b84855eb5adfe884 |
| `CHEMBL1946170.json` | 97a2393b32c31e2e08e167605f5e30c649a6c1cb2667c0896d433d0554b4ddae |
| `CHEMBL2018096.json` | 11b92393e17e7324ddda0ae9a6121868b042075bfdba847dcde2b5ad9fc18d68 |
| `CHEMBL2040682.json` | 39695a7f97d9529f7af5f92d20c96037ac639483bc06e0dbcee2d69aec7fc875 |
| `CHEMBL2104993.json` | 603e40c07fb019670e5978ab3ac7d95d76b69802696ba259f3dbc8da66e42341 |
| `CHEMBL2105581.json` | 63c2609a212f0fa9eef4f1cf7d73f868dc328959ae337cce496c5efc702e2594 |
| `CHEMBL2105711.json` | 6c7a9c0f5a4dd03ba92135fac8a863b1e4a2306ed3edbcc225f9645ee5b4eb24 |
| `CHEMBL2105980.json` | 6d45c01152b99be070d3b80fbad184be8b6a37d1b95e4a52f81be0927aabc8d1 |
| `CHEMBL2106794.json` | 00bdb5fca740016ee11d639663108265f88757f765ffd89b46c0e6e447b0dd9e |
| `CHEMBL2107825.json` | f0e2377b4f37949db38cbc1d4f8876242e1b0e36a8fd7ad18b53da84ac8479be |
| `CHEMBL2111097.json` | b8ed6d65b6deb2d4a0a8db159762fb57e483bb4523d1e146939bccd0a150fa36 |
| `CHEMBL2146883.json` | fecf4fc3d6e6f2ae12c1487bea064b17f69963ccd0bbc8503b0be44fed7010f6 |
| `CHEMBL2165326.json` | 6c62f55021486cfe99db0307756238de1995127104b5d492f45fc3ba558d9a2a |
| `CHEMBL218394.json` | 6df21d2644bb88b9f14863d6a9193b7431deb2174ddcb7d25b8d0371a47bcd08 |
| `CHEMBL22097.json` | 42f041b78452c6d1e8f154e39be482899c3a0961cf8301f8c552061807392e2e |
| `CHEMBL232201.json` | fd3cf57551fde7a29cac6d523033ec2868bf068e5ec4ff6a628103ed3756e416 |
| `CHEMBL2364608.json` | 83aac34de3019a1ca705288bedabc366de2253c914ae9277bb263bcac1216a30 |
| `CHEMBL237500.json` | d4da967b017f9acbb49ff8c75f5285f78e5d47b48e6ec695ee1c4a82a83a16db |
| `CHEMBL24828.json` | c309ddebf3740a111814ba2ddd46f4f3ecfa7f104bf94250ebbcc8769321a158 |
| `CHEMBL249856.json` | 868252a1c9521972401da54f6fd5a5a8dd29ad033a31e6be6ce29c3c8b340b52 |
| `CHEMBL26.json` | 35cd091f6a093bb7f216a1331e283205a066d624fa8fda44c696aaadda3e1108 |
| `CHEMBL277062.json` | 2fbcc02138f4384c79d06b34f66cf2eab2790693e7369692baf95cbbd72b3ec5 |
| `CHEMBL288441.json` | d2a976f7693aa2af0a898a09d184594e91cd6516292a73c78b03ff1901d23b20 |
| `CHEMBL3039507.json` | 9078af17542bfea24b9c95f2911c6270fbcf1c2d6ebf939caedef88549dcb3d8 |
| `CHEMBL3137308.json` | 7836c51e0e7fa104a6e43343cd09a40ee0961cec4aa27d4e8e50eb3250f06651 |
| `CHEMBL3137320.json` | 70552d5fd4ec5f7524d7e7d39490199878a6211ae67f251949f5fe98d2a095c6 |
| `CHEMBL317094.json` | c89a3abcc54963801ebc6cf36b5a76750fcb9f765e95897f44d16f02b35a11c1 |
| `CHEMBL3301612.json` | ed9a3a4127e5eedda35fb432542d3b59edc1d05c94a9e0393e00a3395460a3b5 |
| `CHEMBL3306803.json` | d5ba5f75cb36e0932c9424f8e1df333ccda56c104089bc65d6edebdd86bed49b |
| `CHEMBL35.json` | 2112c6d644fc091532eb85cd91129342f39991ebf9381bd10792057a32692533 |
| `CHEMBL3707246.json` | 5e4f3f831560ca53a72e28290505fe47ac98b78194ad21661bfc25368028c8e6 |
| `CHEMBL374975.json` | 6a77b0f919eb31b968ad3d6294615654d9f7e4ce4c8e1c9c1074fef5b470bd41 |
| `CHEMBL388590.json` | d92af1fceb78e07b9824d6d5603b9d762c30b69003291e93c57635f405c8ae4e |
| `CHEMBL3889654.json` | f6e43436512079c47da5c38b0e322068a18654e00982217ba38b63133bf6d3cf |
| `CHEMBL3940890.json` | 34209a0f8b26930eb21ca0e2481265fe7b80531540c762bafe7bf1d3d065ae05 |
| `CHEMBL3989958.json` | e1af455ffeee5a33645ae2e05a39b70915818bfcab7e0cd91bccc0797de39531 |
| `CHEMBL404108.json` | e12a202d699fab5bd5c214e39d01332ce96f07999958fe6b94cf61b2cd20db2e |
| `CHEMBL41.json` | f2fd8ecbcca074c60d0d69ef227c27299a8cef078eb2659a447a7b89b51b68df |
| `CHEMBL421.json` | 4b2dc652df35f4afbe088fb0dadb522749b88e3a2f11b0f6216fe65607f77184 |
| `CHEMBL427216.json` | 242552639167fc5911339890b861174232137e5d2e5db7e9d40369d3274932fc |
| `CHEMBL4279047.json` | 0445622ab152fb7b1d99d9b3464ab30624323db41ec8910a9553190d8f8935de |
| `CHEMBL4297403.json` | 1d8f707c19c8abcf6863a5adf6b1d1a130acac4dcb93174d6510db03664afaa3 |
| `CHEMBL4297610.json` | 55bd7cc8d374d7f11c1445cbad3761914337d79fbcd9b5fd7db7f86ab833177d |
| `CHEMBL429910.json` | 29ad7490c482463173d1505fb2a658f6ea7ae5511ae869a1cdeba910b81c6c13 |
| `CHEMBL452.json` | f3ae7d745dd525393bc33ba2e0b4545954155a635ee782c5e47b1bf72d91d950 |
| `CHEMBL46516.json` | 1179bb4293daa96259eb27be95366cef96af2265364b3caef74249556aace5d5 |
| `CHEMBL502835.json` | 12139ed6ddce6301fd2c5f9d8048768b49558f7be580fedb3d9ea790cbbf2521 |
| `CHEMBL505.json` | efc89aa8a6cfe33cacf49a7ebd880033a44eb6802529ab1a5a6075235f0749b2 |
| `CHEMBL506.json` | 78183d2e189ae1f8d2dbc976a2604451c02011ff17e511610a5897d7f57daa54 |
| `CHEMBL51.json` | c2b38079e068aadc5d17b784012d649b10e77363633405b394ee232569c92810 |
| `CHEMBL511.json` | a17ab7fa3d18bfce638dfc507683c3c967c5c87cdf6066c9b673679d62fa1f7a |
| `CHEMBL518924.json` | ad1a0470709bf68e0f6d1fa408aff0dc3b359aaeefccc97711f1d232cd92e299 |
| `CHEMBL54.json` | eb2f26cea9bcc1154bf9d3b7c5014b3132d6c73fe9397b476c20ed4c2ca9beb9 |
| `CHEMBL56337.json` | f28c951970283a206cd100334b0ea675f7c65a580544433069e4f4f0aaece9f0 |
| `CHEMBL577.json` | 586a80ca8628a8d575c4a0e572cc364a33ffdc639ea0b88c7e8a042c95ec98c1 |
| `CHEMBL578767.json` | ff69c5cd4bc2dfe2bd61fbca16fc3817096ba10b12698418be9692b476fb4872 |
| `CHEMBL580.json` | 39fcb4bd5256531e9e48461c41fc188148e95f65cfa997f4facffd4bd1e02800 |
| `CHEMBL595.json` | 4019b0bd48cc431ae817cd4ff6df5602a8191eaae8ecd2c257cd8fa4b7215152 |
| `CHEMBL607400.json` | c9bccc9da002ef20ffc993a74ebc2c0a3682f943c120d2cd7cb45a518394fad9 |
| `CHEMBL620.json` | 27cb30ea1aaa114553fd332af3910c65d1633dc999ffe304a7985eeab3882530 |
| `CHEMBL633.json` | 2a0f4daf92ced56ec30b2b9f21cd7abc5afbada427a1966e58996fcf4ca993ad |
| `CHEMBL639.json` | 735997c898db3c19ee01c624c854495d418233392b124199e8b8fc5259dbc028 |
| `CHEMBL646.json` | ecb8e2ad7c9b5731ca7fcc87f8ffa8fec41299927eb4b00246e9d82afd36f532 |
| `CHEMBL652.json` | 9da61d33db79e10578ee2c13f0a0c3b1abec5b0f68cd8130dfcb7e847e51d314 |
| `CHEMBL65375.json` | 1dcaec305618666eebee300e4b1a1f0914c5f97ad1dfda52db6cf77a131a8078 |
| `CHEMBL808.json` | 57a9420b78f1032f0388efdcd6cebade8c1ceb5615561cc326a1abe00b6e834a |
| `CHEMBL814.json` | ce45e00b5c80c29066a01fe48c0df18fda7eeb135c09243fbecc961540c83aef |
| `CHEMBL820.json` | 695b332754bb0b1303e3b8d76be006763c7a8a85a896581dbf5e63f1661f70d8 |
| `CHEMBL864.json` | 7bc0012a554f5f9f1720c6e40cc4a46032a0f1a97ce246e10b9ec2bfd08dccd4 |
| `CHEMBL865.json` | b41d5f8969512e582f2449dd310ee188e83623051be904338ccb340d0da24543 |
| `CHEMBL894.json` | efa14e70ed8bff1918a234332c01a5193c00235b8d668f2cbd34413759b9b693 |
| `CHEMBL896.json` | 71e20fadaedaf70fc06c2987748bd8e0d98656dcbf5ba90510caa07f5dbda173 |
| `CHEMBL898.json` | dd06804a9561c704206e163dd429f99860ad4474967c769bbaa52f6cf750e4f9 |
| `CHEMBL902.json` | ad1459aacf0e2c5eaecaeee8196f6aa123321cb71b0ae9744476fbd7bf58d345 |
| `CHEMBL91.json` | dc2b8d1b3c86baa9fcf5506677c0792a5735a6fba2ad161ff2c5a84c3c5fb93d |
| `CHEMBL916.json` | 944914edd59e55be70d41e8ff686117179358bf4e0457406a576f02c2bc2d6a9 |
| `CHEMBL92.json` | 69c95c2731a3c5c6bb743f42fb85e9d9656ee69f4dbbbd3b76f08ddad5b84e70 |
| `CHEMBL94454.json` | da21df8af4e94eaaa509847851a3b352ee03bacad41aa71de97c7215700d59d4 |
