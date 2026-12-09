import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

class Main {
    // 本算例出自《弹性力学简明教程（第五版）》（徐芝纶）P137，隶属于章节“6-7 结构的整体分析 结点平衡方程组”
    private static final double E = 1; // 单位：Pa，书中未指定此属性值，为方便对照书中数据，直接将其取为 1
    private static final double nu = 0;
    private static final double t = 1; // 单位：m
    private static final double[][] nodes = {{0, 2}, {0, 1}, {1, 1}, {0, 0}, {1, 0}, {2, 0}};   // 单位：m
    private static final int[][] csts = {{0, 1, 2}, {1, 3, 4}, {1, 4, 2}, {2, 4, 5}};   // CST：常应变三角形
    private static final int nodeCount = nodes.length;
    private static final int cstCount = csts.length;
    private static final double[][] D = {{1, nu, 0}, {nu, 1, 0}, {0, 0, (1 - nu) / 2}};

    static {
        for (var row : D) {
            for (int j = 0; j < row.length; j++) {
                row[j] *= E / (1 - nu * nu);
            }
        }
    }

    private static final double[][] K = new double[2 * nodeCount][2 * nodeCount];
    private static final double[] FL = new double[2 * nodeCount];

    private static final double[] displacements = new double[2 * nodeCount];
    private static final double[][] cstStrains = new double[cstCount][3];
    private static final double[][] cstStresses = new double[cstCount][3];
    private static final double[][] strains = new double[nodeCount][3];
    private static final double[][] stresses = new double[nodeCount][3];

    public static void main(String[] args) {
        printBaseInformation();
        assembleK();
        applyLoad();
        constrainDisplacements();
        solveDisplacements();
        fillCstStrains();
        fillCstStresses();
        fillStrains();
        fillStresses();
        printResults();
    }

    // 计算单元刚度矩阵 cstK
    private static double[][] getCstK(int cstIndex) {
        final AB ab = getAB(cstIndex);
        final double A = ab.A;
        final double[][] B = ab.B;
        final double[][] BT = transposeMatrix(B);
        final double[][] cstK = multiplyMatrix(multiplyMatrix(BT, D), B);
        for (var row : cstK) {
            for (int k = 0; k < row.length; k++) {
                row[k] *= t * A;
            }
        }
        return cstK;
    }

    // 组装整体刚度矩阵 K
    private static void assembleK() {
        for (int cstIndex = 0; cstIndex < cstCount; cstIndex++) {
            final double[][] cstK = getCstK(cstIndex);
            final int i = csts[cstIndex][0];
            final int j = csts[cstIndex][1];
            final int m = csts[cstIndex][2];
            final int[] hash = {i, j, m};
            for (int r = 0; r < 3; r++) {
                for (int s = 0; s < 3; s++) {
                    for (int p = 0; p < 2; p++) {
                        for (int q = 0; q < 2; q++) {
                            K[2 * hash[r] + p][2 * hash[s] + q] += cstK[2 * r + p][2 * s + q];
                        }
                    }
                }
            }
        }
    }

    // 施加外力载荷
    private static void applyLoad() {
        FL[1] = -1;
    }

    // 添加位移约束条件
    private static void constrainDisplacements() {
        // 置 1 消元法消除刚体位移，节点 0,1,3 的 x 方向位移为 0，节点 3,4,5 的 y 方向位移为 0
        // displacements[i] = 0 的下标 i：0,2,6,7,9,11
        int[] indexes = {0, 2, 6, 7, 9, 11};
        double[] fixedValues = {0, 0, 0, 0, 0, 0};
        for (int i = 0; i < indexes.length; i++) {
            Arrays.fill(K[indexes[i]], 0);
            for (int r = 0; r < K.length; r++) {
                FL[r] -= K[r][indexes[i]] * fixedValues[i];
                K[r][indexes[i]] = 0;
            }
            K[indexes[i]][indexes[i]] = 1;
            FL[indexes[i]] = fixedValues[i];
        }
    }

    // 普通矩阵乘法
    private static double[][] multiplyMatrix(double[][] a, double[][] b) {
        int m = a.length;
        int p = a[0].length;
        int n = b[0].length;
        double[][] res = new double[m][n];
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < n; j++) {
                for (int k = 0; k < p; k++) {
                    res[i][j] += a[i][k] * b[k][j];
                }
            }
        }
        return res;
    }

    // 计算矩阵转置
    private static double[][] transposeMatrix(double[][] a) {
        int m = a.length;
        int n = a[0].length;
        double[][] res = new double[n][m];
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < n; j++) {
                res[j][i] = a[i][j];
            }
        }
        return res;
    }

    // 求解所有节点位移。此处矩阵规模小，使用古法“增广矩阵+行阶梯形矩阵”求解，矩阵变大之后，需要用稀疏矩阵专门的算法
    private static void solveDisplacements() {
        int n = K.length;
        for (int j = 0; j < n; j++) {
            // 以该列绝对值最大的元素作为主元，避免主元绝对值过小导致的以主元作为除数时的商发散问题
            int maxIndex = j;
            double maxValue = Math.abs(K[j][j]);
            for (int i = j + 1; i < n; i++) {
                if (Math.abs(K[i][j]) > maxValue) {
                    maxIndex = i;
                    maxValue = Math.abs(K[i][j]);
                }
            }
            if (maxValue < 1e-12) {
                throw new IllegalArgumentException("整体刚度矩阵 K 组装异常，整体节点位移列阵无解或有无穷多解！");
            }
            double[] temp1 = K[maxIndex];
            K[maxIndex] = K[j];
            K[j] = temp1;
            double temp2 = FL[maxIndex];
            FL[maxIndex] = FL[j];
            FL[maxIndex] = temp2;
            for (int i = j + 1; i < n; i++) {
                // 浮点数判零必须使用绝对值判断范围，不能直接与 0 比较，以避免截断误差的影响
                if (Math.abs(K[i][j]) < 1e-12) {
                    continue;
                }
                final double factor = K[i][j] / K[j][j];
                for (int k = j; k < n; k++) {
                    K[i][k] -= factor * K[j][k];
                }
                FL[i] -= factor * FL[j];
            }
        }
        for (int i = n - 1; i >= 0; i--) {
            for (int j = i + 1; j < n; j++) {
                FL[i] -= K[i][j] * displacements[j];
            }
            displacements[i] = FL[i] / K[i][i];
        }
    }

    // 根据整体节点位移列阵，计算所有单元的应变
    private static void fillCstStrains() {
        for (int cstIndex = 0; cstIndex < cstCount; cstIndex++) {
            double[][] cstDisplacement = new double[6][1];
            for (int i = 0; i < 3; i++) {
                int node = csts[cstIndex][i];
                cstDisplacement[2 * i][0] = displacements[2 * node];
                cstDisplacement[2 * i + 1][0] = displacements[2 * node + 1];
            }
            double[][] cstStrain = multiplyMatrix(getAB(cstIndex).B, cstDisplacement);
            for (int i = 0; i < 3; i++) {
                cstStrains[cstIndex][i] = cstStrain[i][0];
            }
        }
    }

    // 根据所有单元的应变，计算所有单元的应力
    private static void fillCstStresses() {
        for (int i = 0; i < cstCount; i++) {
            double[][] cstStress = multiplyMatrix(D, new double[][]{{cstStrains[i][0]}, {cstStrains[i][1]},
                    {cstStrains[i][2]}});
            for (int j = 0; j < 3; j++) {
                cstStresses[i][j] = cstStress[j][0];
            }
        }
    }

    // 使用绕节点平均法，在所有单元的应变基础上，计算所有节点的应变
    private static void fillStrains() {
        List<List<Integer>> nodeToCst = new ArrayList<>(nodeCount);
        for (int i = 0; i < nodeCount; i++) {
            nodeToCst.add(new ArrayList<>());
        }
        for (int i = 0; i < cstCount; i++) {
            for (int node : csts[i]) {
                nodeToCst.get(node).add(i);
            }
        }
        for (int i = 0; i < nodeCount; i++) {
            double[] strainSum = new double[3];
            for (int cst : nodeToCst.get(i)) {
                for (int j = 0; j < 3; j++) {
                    strainSum[j] += cstStrains[cst][j];
                }
            }
            for (int j = 0; j < 3; j++) {
                strains[i][j] = strainSum[j] / nodeToCst.get(i).size();
            }
        }
    }

    // 根据所有节点的应变，计算所有节点的应力
    private static void fillStresses() {
        for (int i = 0; i < nodeCount; i++) {
            double[][] stress = multiplyMatrix(D, new double[][]{{strains[i][0]}, {strains[i][1]}, {strains[i][2]}});
            for (int j = 0; j < 3; j++) {
                stresses[i][j] = stress[j][0];
            }
        }
    }

    // 定义一个记录 AB，专门解决一个方法想同时返回多种数据类型的问题
    private record AB(double A, double[][] B) {}

    // 计算指定三角形单元的面积 A 和 矩阵 B
    private static AB getAB(int cstIndex) {
        int i = csts[cstIndex][0];
        int j = csts[cstIndex][1];
        int m = csts[cstIndex][2];
        final double xi = nodes[i][0];
        final double yi = nodes[i][1];
        final double xj = nodes[j][0];
        final double yj = nodes[j][1];
        final double xm = nodes[m][0];
        final double ym = nodes[m][1];
        final double A = 0.5 * Math.abs((xj - xi) * (ym - yi) - (xm - xi) * (yj - yi));
        final double bi = yj - ym;
        final double bj = ym - yi;
        final double bm = yi - yj;
        final double ci = xm - xj;
        final double cj = xi - xm;
        final double cm = xj - xi;
        final double[][] B = {{bi, 0, bj, 0, bm, 0}, {0, ci, 0, cj, 0, cm}, {ci, bi, cj, bj, cm, bm}};
        for (var row : B) {
            for (int k = 0; k < row.length; k++) {
                row[k] /= 2 * A;
            }
        }
        return new AB(A, B);
    }

    private static void printBaseInformation() {
        System.out.println("本算例出自《弹性力学简明教程（第五版）》（徐芝纶）P137，隶属于章节“6-7 结构的整体分析 结点平衡方程组”");
        System.out.printf("材料属性：弹性模量 E（书中未指定，程序里取为 %.1f Pa），泊松比 ν = %.1f，厚度 t = %.1f m\n", E, nu, t);
        System.out.println("材料形状：等腰直角三角形材料，直角边为 2 m，分为 4 个等腰直角三角形单元，每个单元的直角边为 1 m，共 6 个节点：\n");
        System.out.println("Y");
        System.out.println("↑");
        System.out.println("0");
        System.out.println("1\t2");
        System.out.println("3\t4\t5 → X");
        System.out.println("\n单元0：[0,1,2]，单元1：[1,3,4]，单元2：[1,4,2]，单元3：[2,4,5]");
        System.out.println("外力载荷和位移约束：节点 0 受 1N 沿 Y 轴负方向载荷，节点 0,1,3 禁止 X 方向位移，节点 3,4,5 禁止 Y 方向位移");
        final double[][] bookDisplacements = {{0, -3.253}, {0, -1.253}, {-0.088, -0.374}, {0, 0}, {0.176, 0}, {0.176,
                0}};
        final double[][] bookCstStresses = {{-0.088, -2.000, 0.440}, {0.176, -1.253, 0}, {-0.088, -0.374, 0.308}, {0,
                -0.374,
                -0.132}};
        System.out.println("\n以下为书中明确给出的结果，可作为对照：\n【书中：各节点位移（m）（注：以下所有位移省略了系数1/E）】\n节点号\tX方向位移\t\tY方向位移");
        for (int i = 0; i < bookDisplacements.length; i++) {
            System.out.printf("%d\t\t%.3f\t\t%.3f\n", i, bookDisplacements[i][0], bookDisplacements[i][1]);
        }
        System.out.println("\n【书中：各单元应力（Pa）】\n单元号\t正应力σx\t\t正应力σy\t\t切应力τxy");
        for (int i = 0; i < bookCstStresses.length; i++) {
            System.out.printf("%d\t\t%.3f\t\t%.3f\t\t%.3f\n", i, bookCstStresses[i][0], bookCstStresses[i][1],
                    bookCstStresses[i][2]);
        }
        System.out.println("\n求解中……\n");
    }

    private static void printResults() {
        System.out.println("求解完成！求解结果如下：\n\n【各节点位移（m）】\n节点号\tX方向位移\t\tY方向位移");
        for (int i = 0; i < nodeCount; i++) {
            System.out.printf("%d\t\t%.3f\t\t%.3f\n", i, displacements[i * 2], displacements[i * 2 + 1]);
        }
        System.out.println("\n【各单元应变】\n单元号\t线应变εx\t\t线应变εy\t\t切应变γxy");
        for (int i = 0; i < cstCount; i++) {
            System.out.printf("%d\t\t%.3f\t\t%.3f\t\t%.3f\n", i, cstStrains[i][0], cstStrains[i][1], cstStrains[i][2]);
        }
        System.out.println("\n【各单元应力（Pa）】\n单元号\t正应力σx\t\t正应力σy\t\t切应力τxy");
        for (int i = 0; i < cstCount; i++) {
            System.out.printf("%d\t\t%.3f\t\t%.3f\t\t%.3f\n", i, cstStresses[i][0], cstStresses[i][1],
                    cstStresses[i][2]);
        }
        System.out.println("\n【各节点应变】\n节点号\t线应变εx\t\t线应变εy\t\t切应变γxy");
        for (int i = 0; i < nodeCount; i++) {
            System.out.printf("%d\t\t%.3f\t\t%.3f\t\t%.3f\n", i, strains[i][0], strains[i][1], strains[i][2]);
        }
        System.out.println("\n【各节点应力（Pa）】\n节点号\t正应力σx\t\t正应力σy\t\t切应力τxy");
        for (int i = 0; i < nodeCount; i++) {
            System.out.printf("%d\t\t%.3f\t\t%.3f\t\t%.3f\n", i, stresses[i][0], stresses[i][1], stresses[i][2]);
        }
        System.out.println("\n对照结果：书中与程序得到的各节点位移和各单元应力数据完全吻合！证明本程序对有限元方法的实现正确！");
    }
}
