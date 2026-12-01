/*
 * 锁存模式并调度矩阵ROM、核心及流接口。
 * 模式决定Z、基矩阵行数和ROM起始地址。
 * 一帧配置固定后不能随外部模式信号变化而改变内部寻址。
 */
module ldpc_nms_nudt_top #(
    // 可配置参数 APP_WIDTH：用于后验软值位宽；按声明类型表示相应值。
    parameter APP_WIDTH       = 9,
    parameter C2V_WIDTH       = 7,
    parameter BASE_MAT_ROW    = 28,    // 最大 base-row 数
    // 可配置参数 BASE_MAT_COL：用于基矩阵列数；按声明类型表示相应值。
    parameter BASE_MAT_COL    = 32,
    parameter BLK_SIZE        = 128,   // 最大 Z
    parameter ROW_WEIGHT      = 8,    // 必须和 MATLAB 脚本里的 MAX_ROW_WEIGHT 一致
    // 可配置参数 MAX_ITER：用于迭代；按声明类型表示相应值。
    parameter MAX_ITER        = 27,

    //====================================================
    // 合并后的 2 个 ROM 文件
    // idx merged:
    //   每行格式 = row_w | idx0 | idx1 | ... | idx9
    //
    // shift merged:
    //====================================================
    parameter IDX_FILE_MERGED   = "H_idx_bin_merged.mem",
    // 可配置参数 SHIFT_FILE_MERGED：用于循环移位；按声明类型表示相应值。
    parameter SHIFT_FILE_MERGED = "H_shift_bin_merged.mem"
)(
    input  wire                          i_clk,
    // 输入接口 i_rst_n：用于复位项数；按声明类型表示相应值。
    input  wire                          i_rst_n,
    input  wire [3:0]                    i_rate_mode,

    // 初始化输入：逐个 APP 标量写入
    input  wire                          s_init_valid,
    // 输出接口 m_init_ready：用于接收就绪；按声明类型表示相应值。
    output wire                          m_init_ready,
    // 输入接口 s_init_last：用于末项标志；按声明类型表示相应值。
    input  wire                          s_init_last,
    input  wire [4:0]                    s_init_blk_addr,
    // 输入接口 s_init_z_addr：用于地址；位段[6:0]表示相应值。
    input  wire [6:0]                    s_init_z_addr,
    input  wire [APP_WIDTH-1:0]          s_init_app,

    // 输出流
    output wire                          m_code_valid,
    // 输入接口 s_code_ready：用于码字接收就绪；按声明类型表示相应值。
    input  wire                          s_code_ready,
    output wire                          m_code_last,
    // 输出接口 m_code_data_app：用于码字数据后验软值；位段[APP_WIDTH-1:0]表示相应值。
    output wire [APP_WIDTH-1:0]          m_code_data_app
);

    // 局部常量 BASE_ROW_AWIDTH：用于校验行地址位宽；按声明类型表示相应值。
    localparam BASE_ROW_AWIDTH = $clog2(BASE_MAT_ROW);
    localparam ROWW_W          = $clog2(ROW_WEIGHT + 1);
    // 局部常量 COL_WIDTH：用于列块位宽；按声明类型表示相应值。
    localparam COL_WIDTH       = $clog2(BASE_MAT_COL);
    localparam SHIFT_W         = $clog2(BLK_SIZE);
    // 局部常量 ITER_W：用于迭代位宽；按声明类型表示相应值。
    localparam ITER_W          = $clog2(MAX_ITER + 1);
    // 局部常量 ZNUM_W：用于位宽；按声明类型表示相应值。
    localparam ZNUM_W          = SHIFT_W + 1;

    // H_idx_bin 每行格式 = row_w | idx0 | idx1 | ... | idx9
    localparam IDX_ROM_W       = ROWW_W + ROW_WEIGHT * COL_WIDTH;

    //====================================================
    // merged ROM 地址规划
    //
    // mode0 : 16x32 Z=8     -> 16 行   [0   ~ 15 ]
    // mode1 : 16x32 Z=16    -> 16 行   [16  ~ 31 ]
    // mode2 : 16x32 Z=32    -> 16 行   [32  ~ 47 ]
    // mode3 : 16x32 Z=64    -> 16 行   [48  ~ 63 ]
    //
    // mode4 : 24x32 Z=16    -> 24 行   [64  ~ 87 ]
    // mode5 : 24x32 Z=32    -> 24 行   [88  ~ 111]
    // mode6 : 24x32 Z=64    -> 24 行   [112 ~ 135]
    // mode7 : 24x32 Z=128   -> 24 行   [136 ~ 159]
    //
    // mode8 : 28x32 Z=32    -> 28 行   [160 ~ 187]
    // mode9 : 28x32 Z=64    -> 28 行   [188 ~ 215]
    // mode10: 28x32 Z=128   -> 28 行   [216 ~ 243]
    //====================================================
    localparam MODE0_BASE   = 0;
    // 局部常量 MODE1_BASE：用于局部量；按声明类型表示相应值。
    localparam MODE1_BASE   = MODE0_BASE  + 16;
    localparam MODE2_BASE   = MODE1_BASE  + 16;
    // 局部常量 MODE3_BASE：用于局部量；按声明类型表示相应值。
    localparam MODE3_BASE   = MODE2_BASE  + 16;
    localparam MODE4_BASE   = MODE3_BASE  + 16;
    // 局部常量 MODE5_BASE：用于局部量；按声明类型表示相应值。
    localparam MODE5_BASE   = MODE4_BASE  + 24;
    // 局部常量 MODE6_BASE：用于局部量；按声明类型表示相应值。
    localparam MODE6_BASE   = MODE5_BASE  + 24;
    localparam MODE7_BASE   = MODE6_BASE  + 24;
    // 局部常量 MODE8_BASE：用于局部量；按声明类型表示相应值。
    localparam MODE8_BASE   = MODE7_BASE  + 24;
    localparam MODE9_BASE   = MODE8_BASE  + 28;
    // 局部常量 MODE10_BASE：用于局部量；按声明类型表示相应值。
    localparam MODE10_BASE  = MODE9_BASE  + 28;

    // 局部常量 TOTAL_ROM_ROW：用于累计矩阵只读表校验行；按声明类型表示相应值。
    localparam TOTAL_ROM_ROW = MODE10_BASE + 28;  // 244
    localparam ROM_ADDR_W    = $clog2(TOTAL_ROM_ROW);

    //====================================================
    // 状态机
    //====================================================
    // 局部常量 S_IDLE：用于局部量；按声明类型表示相应值。
    localparam S_IDLE   = 2'd0;
    localparam S_LOAD   = 2'd1;
    // 局部常量 S_DECODE：用于局部量；按声明类型表示相应值。
    localparam S_DECODE = 2'd2;
    localparam S_OUTPUT = 2'd3;

    // 过程变量 state：用于状态；位段[1:0]表示相应值。
    reg [1:0] state;

    //====================================================
    // mode 锁存：一帧内固定
    //====================================================
    // 过程变量 r_mode_sel：用于模式；位段[3:0]表示相应值。
    reg  [3:0] r_mode_sel;
    wire [3:0] w_mode_sel;

    // 为模式 w_mode_sel 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_mode_sel = (state == S_IDLE) ? i_rate_mode : r_mode_sel;

    //====================================================
    // mode 配置
    //====================================================
    reg [BASE_ROW_AWIDTH-1:0]     cfg_base_row_num;
    // 过程变量 cfg_blk_size：用于块容量；位段[ZNUM_W-1:0]表示相应值。
    reg [ZNUM_W-1:0]              cfg_blk_size;
    reg [ROM_ADDR_W-1:0]          cfg_mode_base_addr;

    // 连接信号 idx_row_pack_all：用于索引校验行；位段[IDX_ROM_W-1:0]表示相应值。
    wire [IDX_ROM_W-1:0]                idx_row_pack_all;
    // 连接信号 shift_flat_all：用于循环移位；位段[ROW_WEIGHT*SHIFT_W-1:0]表示相应值。
    wire [ROW_WEIGHT*SHIFT_W-1:0]       shift_flat_all;

    wire [ROWW_W-1:0]                   row_w;
    // 连接信号 col_idx_flat：用于列块索引；位段[ROW_WEIGHT*COL_WIDTH-1:0]表示相应值。
    wire [ROW_WEIGHT*COL_WIDTH-1:0]     col_idx_flat;
    wire [ROW_WEIGHT*SHIFT_W-1:0]       cfg_shift_flat;
    // 连接信号 cfg_idx_row_pack：用于索引校验行；位段[IDX_ROM_W-1:0]表示相应值。
    wire [IDX_ROM_W-1:0]                cfg_idx_row_pack;

    // 连接信号 w_cfg_last_row：用于末项标志校验行；位段[BASE_ROW_AWIDTH-1:0]表示相应值。
    wire [BASE_ROW_AWIDTH-1:0] w_cfg_last_row;
    assign w_cfg_last_row = cfg_base_row_num - 1'b1;

    //====================================================
    // 初始化握手
    //====================================================
    // 连接信号 core_init_ready：用于接收就绪；按声明类型表示相应值。
    wire core_init_ready;
    wire core_init_hs;

    // 连接信号 core_init_valid：用于有效标志；按声明类型表示相应值。
    wire core_init_valid;
    wire core_init_last;

    // 更新接收就绪 m_init_ready，供下面依赖该量的计算或存储访问使用。
    assign m_init_ready    = ((state == S_IDLE) || (state == S_LOAD)) && core_init_ready;
    // 更新局部量 core_init_hs，供下面依赖该量的计算或存储访问使用。
    assign core_init_hs    = s_init_valid && m_init_ready;
    assign core_init_valid = ((state == S_IDLE) || (state == S_LOAD)) ? s_init_valid : 1'b0;
    // 更新末项标志 core_init_last，供下面依赖该量的计算或存储访问使用。
    assign core_init_last  = core_init_hs && s_init_last;

    wire decode_start_pulse;
    // 更新启动 decode_start_pulse，供下面依赖该量的计算或存储访问使用。
    assign decode_start_pulse = core_init_last;

    //====================================================
    // base row 调度
    //====================================================
    reg  [BASE_ROW_AWIDTH-1:0] base_row_cnt;
    // 过程变量 cur_layer_row：用于层校验行；位段[BASE_ROW_AWIDTH-1:0]表示相应值。
    reg  [BASE_ROW_AWIDTH-1:0] cur_layer_row;
    // 过程变量 iter_cnt：用于迭代计数；位段[ITER_W-1:0]表示相应值。
    reg  [ITER_W-1:0]          iter_cnt;
    reg                        feed_done;

    //====================================================
    // merged ROM 地址
    //====================================================
    // 连接信号 rom_row_addr：用于矩阵只读表校验行地址；位段[ROM_ADDR_W-1:0]表示相应值。
    wire [ROM_ADDR_W-1:0] rom_row_addr;
    assign rom_row_addr = cfg_mode_base_addr + {{(ROM_ADDR_W-BASE_ROW_AWIDTH){1'b0}}, base_row_cnt};


    //====================================================
    // 1 个 shift ROM
    // 注意：merged shift 文件每行已经统一扩成 ROW_WEIGHT*SHIFT_W 位宽
    //====================================================
    // 更新局部量 keep_hierarchy，供下面依赖该量的计算或存储访问使用。
    (* keep_hierarchy = "yes", dont_touch = "yes" *)
    rom #(
        // 子模块端口 BASE_ROW 连接到 TOTAL_ROM_ROW；该连线传递校验行相关信号。
        .BASE_ROW   (TOTAL_ROM_ROW),
        .ADDR_WIDTH (ROM_ADDR_W),
        // 子模块端口 DATA_WIDTH 连接到 ROW_WEIGHT*SHIFT_W；该连线传递数据位宽相关信号。
        .DATA_WIDTH (ROW_WEIGHT*SHIFT_W),
        .INIT_FILE  (SHIFT_FILE_MERGED)
    ) u_qc_shift_all (
        // 子模块端口 clk 连接到 i_clk；该连线传递时钟相关信号。
        .clk   (i_clk),
        .raddr (rom_row_addr),
        // 子模块端口 rdout 连接到 shift_flat_all；该连线传递局部量相关信号。
        .rdout (shift_flat_all)
    );

    //====================================================
    // 1 个 idx ROM
    //====================================================
    // 更新局部量 keep_hierarchy，供下面依赖该量的计算或存储访问使用。
    (* keep_hierarchy = "yes", dont_touch = "yes" *)
    rom #(
        .BASE_ROW   (TOTAL_ROM_ROW),
        // 子模块端口 ADDR_WIDTH 连接到 ROM_ADDR_W；该连线传递地址位宽相关信号。
        .ADDR_WIDTH (ROM_ADDR_W),
        .DATA_WIDTH (IDX_ROM_W),
        // 子模块端口 INIT_FILE 连接到 IDX_FILE_MERGED；该连线传递局部量相关信号。
        .INIT_FILE  (IDX_FILE_MERGED)
    ) u_H_idx_all (
        // 子模块端口 clk 连接到 i_clk；该连线传递时钟相关信号。
        .clk   (i_clk),
        .raddr (rom_row_addr),
        // 子模块端口 rdout 连接到 idx_row_pack_all；该连线传递局部量相关信号。
        .rdout (idx_row_pack_all)
    );



    //====================================================
    // mode -> 配置映射
    //====================================================
    always @(*) begin
        cfg_base_row_num   = 16;
        // 更新块容量 cfg_blk_size，供下面依赖该量的计算或存储访问使用。
        cfg_blk_size       = 8;
        cfg_mode_base_addr = MODE0_BASE;

        // 按当前状态或模式选择唯一处理分支；默认分支处理未列出的取值。
        case (w_mode_sel)
            4'd0:  begin
                // 更新校验行 cfg_base_row_num，供下面依赖该量的计算或存储访问使用。
                cfg_base_row_num   = 16;
                cfg_blk_size       = 8;
                // 更新模式地址 cfg_mode_base_addr，供下面依赖该量的计算或存储访问使用。
                cfg_mode_base_addr = MODE0_BASE;
            end
            4'd1:  begin
                cfg_base_row_num   = 16;
                // 更新块容量 cfg_blk_size，供下面依赖该量的计算或存储访问使用。
                cfg_blk_size       = 16;
                cfg_mode_base_addr = MODE1_BASE;
            end
            4'd2:  begin
                // 更新校验行 cfg_base_row_num，供下面依赖该量的计算或存储访问使用。
                cfg_base_row_num   = 16;
                // 更新块容量 cfg_blk_size，供下面依赖该量的计算或存储访问使用。
                cfg_blk_size       = 32;
                cfg_mode_base_addr = MODE2_BASE;
            end
            4'd3:  begin
                // 更新校验行 cfg_base_row_num，供下面依赖该量的计算或存储访问使用。
                cfg_base_row_num   = 16;
                cfg_blk_size       = 64;
                // 更新模式地址 cfg_mode_base_addr，供下面依赖该量的计算或存储访问使用。
                cfg_mode_base_addr = MODE3_BASE;
            end

            4'd4:  begin
                // 更新校验行 cfg_base_row_num，供下面依赖该量的计算或存储访问使用。
                cfg_base_row_num   = 24;
                cfg_blk_size       = 16;
                // 更新模式地址 cfg_mode_base_addr，供下面依赖该量的计算或存储访问使用。
                cfg_mode_base_addr = MODE4_BASE;
            end
            4'd5:  begin
                cfg_base_row_num   = 24;
                // 更新块容量 cfg_blk_size，供下面依赖该量的计算或存储访问使用。
                cfg_blk_size       = 32;
                cfg_mode_base_addr = MODE5_BASE;
            end
            4'd6:  begin
                // 更新校验行 cfg_base_row_num，供下面依赖该量的计算或存储访问使用。
                cfg_base_row_num   = 24;
                // 更新块容量 cfg_blk_size，供下面依赖该量的计算或存储访问使用。
                cfg_blk_size       = 64;
                cfg_mode_base_addr = MODE6_BASE;
            end
            4'd7:  begin
                // 更新校验行 cfg_base_row_num，供下面依赖该量的计算或存储访问使用。
                cfg_base_row_num   = 24;
                cfg_blk_size       = 128;
                // 更新模式地址 cfg_mode_base_addr，供下面依赖该量的计算或存储访问使用。
                cfg_mode_base_addr = MODE7_BASE;
            end

            4'd8:  begin
                cfg_base_row_num   = 28;
                // 更新块容量 cfg_blk_size，供下面依赖该量的计算或存储访问使用。
                cfg_blk_size       = 32;
                // 更新模式地址 cfg_mode_base_addr，供下面依赖该量的计算或存储访问使用。
                cfg_mode_base_addr = MODE8_BASE;
            end
            4'd9:  begin
                cfg_base_row_num   = 28;
                // 更新块容量 cfg_blk_size，供下面依赖该量的计算或存储访问使用。
                cfg_blk_size       = 64;
                cfg_mode_base_addr = MODE9_BASE;
            end
            4'd10: begin
                // 更新校验行 cfg_base_row_num，供下面依赖该量的计算或存储访问使用。
                cfg_base_row_num   = 28;
                // 更新块容量 cfg_blk_size，供下面依赖该量的计算或存储访问使用。
                cfg_blk_size       = 128;
                cfg_mode_base_addr = MODE10_BASE;
            end

            default: begin
                // 更新校验行 cfg_base_row_num，供下面依赖该量的计算或存储访问使用。
                cfg_base_row_num   = 16;
                cfg_blk_size       = 8;
                // 更新模式地址 cfg_mode_base_addr，供下面依赖该量的计算或存储访问使用。
                cfg_mode_base_addr = MODE0_BASE;
            end
        endcase
    end

    assign cfg_idx_row_pack = idx_row_pack_all;
    // 更新循环移位 cfg_shift_flat，供下面依赖该量的计算或存储访问使用。
    assign cfg_shift_flat   = shift_flat_all;

    // 从打包总线提取相应位段形成校验行 row_w，位段位置必须与接口打包定义一致。
    assign row_w        = cfg_idx_row_pack[IDX_ROM_W-1 : ROW_WEIGHT*COL_WIDTH];
    assign col_idx_flat = cfg_idx_row_pack[ROW_WEIGHT*COL_WIDTH-1 : 0];

    //====================================================
    // core layer 接口
    //====================================================
    // 连接信号 core_layer_ready：用于层接收就绪；按声明类型表示相应值。
    wire core_layer_ready;
    wire core_layer_done;

    // 连接信号 core_layer_valid：用于层有效标志；按声明类型表示相应值。
    wire core_layer_valid;
    // 连接信号 layer_fire：用于层；按声明类型表示相应值。
    wire layer_fire;
    wire last_layer_done;

    // 更新层有效标志 core_layer_valid，供下面依赖该量的计算或存储访问使用。
    assign core_layer_valid = (state == S_DECODE) && !feed_done;
    assign layer_fire       = core_layer_valid && core_layer_ready;

    // 更新末项标志层完成 last_layer_done，供下面依赖该量的计算或存储访问使用。
    assign last_layer_done  = core_layer_done &&
                              (cur_layer_row == w_cfg_last_row) &&
                              (iter_cnt == MAX_ITER - 1);

    wire out_start_pulse;
    // 更新输出启动 out_start_pulse，供下面依赖该量的计算或存储访问使用。
    assign out_start_pulse = last_layer_done;

    //====================================================
    // core 输出接口
    //====================================================
    // 连接信号 core_code_valid：用于码字有效标志；按声明类型表示相应值。
    wire                 core_code_valid;
    wire                 core_code_last;
    // 连接信号 core_output_done：用于输出完成；按声明类型表示相应值。
    wire                 core_output_done;
    wire [APP_WIDTH-1:0] core_code_data_app;

    // 连接信号 core_code_ready：用于码字接收就绪；按声明类型表示相应值。
    wire core_code_ready;
    assign core_code_ready = (state == S_OUTPUT) ? s_code_ready : 1'b0;

    // 为码字有效标志 m_code_valid 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign m_code_valid    = (state == S_OUTPUT) ? core_code_valid    : 1'b0;
    // 为码字末项标志 m_code_last 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign m_code_last     = (state == S_OUTPUT) ? core_code_last     : 1'b0;
    assign m_code_data_app = (state == S_OUTPUT) ? core_code_data_app : {APP_WIDTH{1'b0}};

    //====================================================
    // core 实例
    //====================================================
    ldpc_nms_core #(
        // 子模块端口 BASE_MAT_ROW 连接到 BASE_MAT_ROW；该连线传递基矩阵行数相关信号。
        .BASE_MAT_ROW   (BASE_MAT_ROW),
        .BASE_MAT_COL   (BASE_MAT_COL),
        // 子模块端口 BLK_SIZE 连接到 BLK_SIZE；该连线传递块容量相关信号。
        .BLK_SIZE       (BLK_SIZE),
        // 子模块端口 MAX_ROW_WEIGHT 连接到 ROW_WEIGHT；该连线传递最大行度数相关信号。
        .MAX_ROW_WEIGHT (ROW_WEIGHT),
        .ITER_W         (ITER_W),
        // 子模块端口 APP_W 连接到 APP_WIDTH；该连线传递后验软值位宽相关信号。
        .APP_W          (APP_WIDTH),
        .C2V_W          (C2V_WIDTH)
    ) u_core (
        // 子模块端口 clk 连接到 i_clk；该连线传递时钟相关信号。
        .clk             (i_clk),
        .rst_n           (i_rst_n),

        // 子模块端口 i_mode_blk_size 连接到 cfg_blk_size；该连线传递模式块容量相关信号。
        .i_mode_blk_size (cfg_blk_size),

        // 子模块端口 i_init_valid 连接到 core_init_valid；该连线传递有效标志相关信号。
        .i_init_valid    (core_init_valid),
        .i_init_last     (core_init_last),
        // 子模块端口 i_init_blk_addr 连接到 s_init_blk_addr；该连线传递块地址相关信号。
        .i_init_blk_addr (s_init_blk_addr),
        .i_init_z_addr   (s_init_z_addr),
        // 子模块端口 i_init_app 连接到 s_init_app；该连线传递后验软值相关信号。
        .i_init_app      (s_init_app),
        // 子模块端口 o_init_ready 连接到 core_init_ready；该连线传递接收就绪相关信号。
        .o_init_ready    (core_init_ready),

        .i_layer_valid   (core_layer_valid),
        // 子模块端口 o_layer_ready 连接到 core_layer_ready；该连线传递层接收就绪相关信号。
        .o_layer_ready   (core_layer_ready),
        .i_base_row_addr (base_row_cnt),
        // 子模块端口 i_row_w 连接到 row_w；该连线传递当前行度数相关信号。
        .i_row_w         (row_w),
        .i_col_idx_flat  (col_idx_flat),
        // 子模块端口 i_shift_flat 连接到 cfg_shift_flat；该连线传递循环移位相关信号。
        .i_shift_flat    (cfg_shift_flat),
        // 子模块端口 o_layer_done 连接到 core_layer_done；该连线传递层完成相关信号。
        .o_layer_done    (core_layer_done),

        .i_iter_cnt      (iter_cnt),
        // 子模块端口 i_output_start 连接到 out_start_pulse；该连线传递输出启动相关信号。
        .i_output_start  (out_start_pulse),
        .i_code_ready    (core_code_ready),
        // 子模块端口 o_code_valid 连接到 core_code_valid；该连线传递码字有效标志相关信号。
        .o_code_valid    (core_code_valid),
        .o_code_last     (core_code_last),
        // 子模块端口 o_code_data_app 连接到 core_code_data_app；该连线传递码字数据后验软值相关信号。
        .o_code_data_app (core_code_data_app),
        // 子模块端口 o_output_done 连接到 core_output_done；该连线传递输出完成相关信号。
        .o_output_done   (core_output_done)
    );

    //====================================================
    // 状态机
    //====================================================
    always @(posedge i_clk or negedge i_rst_n) begin
        if (!i_rst_n) begin
            // 安排状态 state 的非阻塞更新；右侧使用本次过程求值时的数据。
            state <= S_IDLE;
        end
        else begin
            // 按当前状态或模式选择唯一处理分支；默认分支处理未列出的取值。
            case (state)
                // S_IDLE阶段：处理局部量相关操作；转移条件以下面的握手及完成标志为准。
                S_IDLE: begin
                    if (core_init_hs) begin
                        // 仅在 s_init_last 成立时进入下面分支，决定末项标志的处理路径。
                        if (s_init_last)
                            state <= S_DECODE;
                        // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
                        else
                            state <= S_LOAD;
                    end
                end

                // S_LOAD阶段：处理装载相关操作；转移条件以下面的握手及完成标志为准。
                S_LOAD: begin
                    // 仅在 decode_start_pulse 成立时进入下面分支，决定启动的处理路径。
                    if (decode_start_pulse)
                        state <= S_DECODE;
                end

                // S_DECODE阶段：处理局部量相关操作；转移条件以下面的握手及完成标志为准。
                S_DECODE: begin
                    if (out_start_pulse)
                        // 安排状态 state 的非阻塞更新；右侧使用本次过程求值时的数据。
                        state <= S_OUTPUT;
                end

                S_OUTPUT: begin
                    // 仅在 core_output_done 成立时进入下面分支，决定输出完成的处理路径。
                    if (core_output_done)
                        // 安排状态 state 的非阻塞更新；右侧使用本次过程求值时的数据。
                        state <= S_IDLE;
                end

                default: begin
                    state <= S_IDLE;
                end
            endcase
        end
    end

    //====================================================
    // 锁存 mode：一帧内固定
    //====================================================
    always @(posedge i_clk or negedge i_rst_n) begin
        // 检查对象或本分支的前提，条件为 !i_rst_n；不满足后续要求时不继续使用对应数据。
        if (!i_rst_n)
            r_mode_sel <= 4'd0;
        // 仅在 (state == S_IDLE) && core_init_hs 成立时进入下面分支，决定状态的处理路径。
        else if ((state == S_IDLE) && core_init_hs)
            // 安排模式 r_mode_sel 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_mode_sel <= i_rate_mode;
    end

    //====================================================
    // base row 计数
    //====================================================
    always @(posedge i_clk or negedge i_rst_n) begin
        if (!i_rst_n) begin
            // 安排校验行计数 base_row_cnt 的非阻塞更新；右侧使用本次过程求值时的数据。
            base_row_cnt <= {BASE_ROW_AWIDTH{1'b0}};
        end
        else if (state != S_DECODE) begin
            // 安排校验行计数 base_row_cnt 的非阻塞更新；右侧使用本次过程求值时的数据。
            base_row_cnt <= {BASE_ROW_AWIDTH{1'b0}};
        end
        else if (layer_fire) begin
            // 仅在 base_row_cnt == w_cfg_last_row 成立时进入下面分支，决定校验行计数、末项标志校验行的处理路径。
            if (base_row_cnt == w_cfg_last_row)
                // 安排校验行计数 base_row_cnt 的非阻塞更新；右侧使用本次过程求值时的数据。
                base_row_cnt <= {BASE_ROW_AWIDTH{1'b0}};
            else
                // 安排校验行计数 base_row_cnt 的非阻塞更新；右侧使用本次过程求值时的数据。
                base_row_cnt <= base_row_cnt + 1'b1;
        end
    end

    always @(posedge i_clk or negedge i_rst_n) begin
        if (!i_rst_n) begin
            // 安排层校验行 cur_layer_row 的非阻塞更新；右侧使用本次过程求值时的数据。
            cur_layer_row <= {BASE_ROW_AWIDTH{1'b0}};
        end
        // 仅在 state != S_DECODE 成立时进入下面分支，决定状态的处理路径。
        else if (state != S_DECODE) begin
            cur_layer_row <= {BASE_ROW_AWIDTH{1'b0}};
        end
        // 仅在 layer_fire 成立时进入下面分支，决定层的处理路径。
        else if (layer_fire) begin
            cur_layer_row <= base_row_cnt;
        end
    end

    //====================================================
    // 迭代计数
    //====================================================
    always @(posedge i_clk or negedge i_rst_n) begin
        // 检查对象或本分支的前提，条件为 !i_rst_n；不满足后续要求时不继续使用对应数据。
        if (!i_rst_n) begin
            iter_cnt <= {ITER_W{1'b0}};
        end
        // 仅在 state != S_DECODE 成立时进入下面分支，决定状态的处理路径。
        else if (state != S_DECODE) begin
            // 安排迭代计数 iter_cnt 的非阻塞更新；右侧使用本次过程求值时的数据。
            iter_cnt <= {ITER_W{1'b0}};
        end
        else if (core_layer_done && (cur_layer_row == w_cfg_last_row)) begin
            // 仅在 iter_cnt != MAX_ITER-1 成立时进入下面分支，决定迭代计数、迭代的处理路径。
            if (iter_cnt != MAX_ITER-1)
                iter_cnt <= iter_cnt + 1'b1;
        end
    end

    //====================================================
    // 最后一层最后一次迭代后停止继续发 layer
    //====================================================
    always @(posedge i_clk or negedge i_rst_n) begin
        // 检查对象或本分支的前提，条件为 !i_rst_n；不满足后续要求时不继续使用对应数据。
        if (!i_rst_n) begin
            feed_done <= 1'b0;
        end
        // 仅在 state != S_DECODE 成立时进入下面分支，决定状态的处理路径。
        else if (state != S_DECODE) begin
            // 把完成 feed_done 置为初始零值或空值，避免沿用未准备的状态。
            feed_done <= 1'b0;
        end
        else if (last_layer_done) begin
            // 安排完成 feed_done 的非阻塞更新；右侧使用本次过程求值时的数据。
            feed_done <= 1'b1;
        end
    end

endmodule
