# End-to-End Policy-Aware Key Reconfiguration

48 个签名进程各自运行在一个 Kubernetes Pod 中。16 个逻辑站点各占一个命名空间，每站三个签名 Deployment。每个站点拥有一个运维 ServiceAccount，12 个发布 ServiceAccount 分阶段获得跨站的具名 Deployment 更新权限。实验固定 Kubernetes 1.35.0 和 kind 0.31.0，四个 kind 节点运行于同一主机。

候选 RoleBinding 先在 16 个预检命名空间生效。这些命名空间有相同的具名 Deployment，所有预检 Deployment 均为零副本。控制器对 28 个实际 ServiceAccount、48 个对象和两个动词 `patch`、`update` 调用授权 API，每次完整快照共 2,688 个 SubjectAccessReview。路径顶点次序来自有效授权关系。实验特意将路径写成非编号次序，以检验重排后的矩阵行确实分发给对应签名者。正式授权后再次逐对象查询并匹配预检快照。

新布局经 4 个固定源 Pod 重新分发。源端各自生成随机子份额，接收端按代累加。源与接收端身份由独立证书通过 mTLS 认证。协调器仅在每次试验初始化测试密钥时充当可信 dealer，之后通过两轮分布式 Ristretto 签名核验公钥。Affine 和 Exact 跑相同路径、源组和调度。Exact 复用原稿 r6 工件中的四边、八边和重复路径构造，对应实验计划里的 R7 Exact 组。

## 顺序对照

安全流程在每个新代的份额就绪和原公钥验签通过后切换探测的路由，等待旧代请求退出，收齐 48 个旧份额与临时接收状态清理回执，再启用新授权。提前开放试验用独立的一次性测试密钥，先在隔离实验集群启用同一批绑定，再由受信协调器检查旧代是否仍存在。联合视图核验将新暴露的一个域与一个额外观察者代入原稿的线性审计。试验不从授权身份读取真实进程中的原始标量。

每个过程使用新密钥和独立随机性。隐私证据适用于已有的诚实执行、私密认证通道、被动观察和及时擦除模型。清理回执覆盖程序可访问的旧份额、旧代签名随机数和迁移接收状态。实验环境的容器、Python 对象和底层介质属于不同层次的状态。

## 计量

- 合法四元组和禁止四元组由实际授权导出的域计算。离线重放检查所有 0 至 4 人联盟的矩阵秩，并检查每个五人组包含已验证的授权四元组。Shamir 4/5 在同一权限清单上提供策略负对照。
- 持有量按每密钥的原始域元素计。稳定期峰值和两代并存的份额峰值分别记录。两代并存计数只覆盖接收端持有的份额。
- 字节计数覆盖 188 条远端源至接收端连接，分别记录 32 字节标量净荷、明文帧与 ACK、TLS 数据记录及握手。四次本地自交付的净荷另列。控制面请求、签名探测、TCP/IP 报头和重传不计入这项重分发字节指标。
- 总时间从预检 RoleBinding 提交计到正式授权复查通过。相同拓扑的已生成矩阵可缓存，份额和密钥随机性每次重新生成。离线秩审计不计入在线延迟。
- 每 100 ms 启动一次固定合法四元组的签名探测，前一请求耗时超过间隔时等待其完成。记录失败、失败窗口和相邻成功探测之间的最大间隔。采样结果对应这组探测及单机环境。

## 复跑

需要 Docker、固定版本的 kind 和 kubectl、OpenSSL 及宿主机 Python 3。从研究根目录执行。以下创建的是专用集群及私有的临时 kubeconfig。

```bash
export PYTHONPATH=.:research PYTHONDONTWRITEBYTECODE=1
lab=$(mktemp -d)
kind create cluster --name policy-reconfig-replay --config experiments/policy_reconfiguration/kind.yaml \
  --kubeconfig "$lab/kubeconfig" \
  --image kindest/node:v1.35.0@sha256:452d707d4862f52530247495d180205e029056831160e22870e37e3f6c1ac31f
bash experiments/policy_reconfiguration/build-context.sh "$lab/build"
docker build -t odss-policy:20261203 "$lab/build"
kind load docker-image --name policy-reconfig-replay odss-policy:20261203
python3 -m experiments.policy_reconfiguration.cluster --kubeconfig "$lab/kubeconfig" \
  --context kind-policy-reconfig-replay
kubectl --kubeconfig "$lab/kubeconfig" wait deployment -A \
  -l app.kubernetes.io/part-of=odss-policy-reconfiguration --for=condition=Available --timeout=160s
python3 -m experiments.policy_reconfiguration.cluster --kubeconfig "$lab/kubeconfig" \
  --context kind-policy-reconfig-replay --job policy-full -- --repetitions 10 --keys 1 32 --order-controls
kubectl --kubeconfig "$lab/kubeconfig" -n odss-control wait job/policy-full --for=condition=Complete --timeout=30m
kubectl --kubeconfig "$lab/kubeconfig" -n odss-control logs job/policy-full > "$lab/full.jsonl"
python3 -m experiments.policy_reconfiguration.audit "$lab/full.jsonl" \
  --summary "$lab/summary.json" --ranks "$lab/matrix-ranks.json"
```

首轮可用 `--last 4 --keys 1 --repetitions 1 --order-controls`。同一组 Deployment 一次只运行一个试验 Job。Job 正常结束时撤掉发布权限并清理所有签名 Pod 的测试份额。重跑的数据按实际日志生成，归档结果位于项目的 `results/kubernetes-policy-reconfiguration-20261203`。
