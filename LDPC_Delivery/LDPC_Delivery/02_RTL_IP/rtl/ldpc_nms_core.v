
/*
 * 执行APP装载、分层节点扫描、C2V写回及结果输出。
 * 相邻展开行并行处理，按地址奇偶使用两个APP存储体。
 * 第一轮把旧C2V视为零，不依赖上一帧缓存内容。
 * 后续轮从压缩行状态恢复旧消息，再计算新消息。
 * SCAN与WRITE-BACK流水标签必须与数据同步推进。
 * 输出背压时保持数据及末项标志，直到握手完成。
 */
module ldpc_nms_core #(
    // 可配置参数 BASE_MAT_ROW：用于基矩阵行数；按声明类型表示相应值。
    parameter BASE_MAT_ROW    = 28,
    parameter BASE_MAT_COL    = 32,
    // 可配置参数 BLK_SIZE：用于块容量；按声明类型表示相应值。
    parameter BLK_SIZE        = 128,
    // 可配置参数 MAX_ROW_WEIGHT：用于最大行度数；按声明类型表示相应值。
    parameter MAX_ROW_WEIGHT  = 8,

    parameter APP_W           = 9,
    // 可配置参数 C2V_W：用于校验到变量消息位宽；按声明类型表示相应值。
    parameter C2V_W           = 7,
    // 可配置参数 V2C_W：用于变量到校验消息位宽；按声明类型表示相应值。
    parameter V2C_W           = APP_W,

    parameter ITER_W          = 5, 

    // 可配置参数 BASE_ROW_AWIDTH：用于校验行地址位宽；按声明类型表示相应值。
    parameter BASE_ROW_AWIDTH = $clog2(BASE_MAT_ROW),
    // 可配置参数 ROWW_W：用于位宽；按声明类型表示相应值。
    parameter ROWW_W          = $clog2(MAX_ROW_WEIGHT + 1),
    parameter COL_WIDTH       = $clog2(BASE_MAT_COL),
    // 可配置参数 SHIFT_W：用于循环移位位宽；按声明类型表示相应值。
    parameter SHIFT_W         = $clog2(BLK_SIZE),

    // 可配置参数 APP_RAM_AW：用于后验软值地址位宽；按声明类型表示相应值。
    parameter APP_RAM_AW      = $clog2(BASE_MAT_COL)
)(
    input  wire                                   clk,
    // 输入接口 rst_n：用于低有效复位；按声明类型表示相应值。
    input  wire                                   rst_n,
    // 输入接口 i_mode_blk_size：用于模式块容量；位段[SHIFT_W:0]表示相应值。
    input  wire [SHIFT_W:0]                       i_mode_blk_size,

    input  wire                                   i_init_valid,
    // 输入接口 i_init_last：用于末项标志；按声明类型表示相应值。
    input  wire                                   i_init_last,
    input  wire [APP_RAM_AW-1:0]                  i_init_blk_addr,
    // 输入接口 i_init_z_addr：用于地址；位段[SHIFT_W-1:0]表示相应值。
    input  wire [SHIFT_W-1:0]                     i_init_z_addr,
    // 输入接口 i_init_app：用于后验软值；位段[APP_W-1:0]表示相应值。
    input  wire [APP_W-1:0]                       i_init_app,
    output wire                                   o_init_ready,

    // 输入接口 i_layer_valid：用于层有效标志；按声明类型表示相应值。
    input  wire                                   i_layer_valid,
    // 输出接口 o_layer_ready：用于层接收就绪；按声明类型表示相应值。
    output wire                                   o_layer_ready,
    input  wire [BASE_ROW_AWIDTH-1:0]             i_base_row_addr,
    // 输入接口 i_row_w：用于当前行度数；位段[ROWW_W-1:0]表示相应值。
    input  wire [ROWW_W-1:0]                      i_row_w,
    // 输入接口 i_col_idx_flat：用于列块索引；位段[MAX_ROW_WEIGHT*COL_WIDTH-1:0]表示相应值。
    input  wire [MAX_ROW_WEIGHT*COL_WIDTH-1:0]    i_col_idx_flat,
    input  wire [MAX_ROW_WEIGHT*SHIFT_W-1:0]      i_shift_flat,
    // 输出接口 o_layer_done：用于层完成；按声明类型表示相应值。
    output wire                                   o_layer_done,

    // 输入接口 i_iter_cnt：用于迭代计数；位段[ITER_W-1:0]表示相应值。
    input  wire [ITER_W-1:0]                      i_iter_cnt,
    input  wire                                   i_output_start,
    // 输入接口 i_code_ready：用于码字接收就绪；按声明类型表示相应值。
    input  wire                                   i_code_ready,
    // 输出接口 o_code_valid：用于码字有效标志；按声明类型表示相应值。
    output wire                                   o_code_valid,
    output wire                                   o_code_last,
    // 输出接口 o_code_data_app：用于码字数据后验软值；位段[APP_W-1:0]表示相应值。
    output wire [APP_W-1:0]                       o_code_data_app,
    output wire                                   o_output_done
);

    // 局部常量 ABS_W：用于绝对值位宽；按声明类型表示相应值。
    localparam ABS_W             = V2C_W - 1;
    // 局部常量 ZCNT_W：用于位宽；按声明类型表示相应值。
    localparam ZCNT_W            = SHIFT_W + 1;
    localparam APP_SCALAR_DEPTH  = BASE_MAT_COL * BLK_SIZE;
    // 局部常量 APP_SCALAR_AW：用于后验软值地址位宽；按声明类型表示相应值。
    localparam APP_SCALAR_AW     = $clog2(APP_SCALAR_DEPTH);
    // 局部常量 APP_BANK_NUM：用于后验软值存储体；按声明类型表示相应值。
    localparam APP_BANK_NUM      = 2;
    localparam APP_BANK_ID_W     = 1;
    // 局部常量 APP_BANK_DEPTH：用于后验软值存储体树深度；按声明类型表示相应值。
    localparam APP_BANK_DEPTH    = (APP_SCALAR_DEPTH + APP_BANK_NUM - 1) / APP_BANK_NUM;
    // 局部常量 APP_BANK_AW：用于后验软值存储体地址位宽；按声明类型表示相应值。
    localparam APP_BANK_AW       = APP_SCALAR_AW - APP_BANK_ID_W;

    localparam C2V_MAG_W      = C2V_W - 1;
    // 局部常量 MIN_IDX_W：用于索引位宽；按声明类型表示相应值。
    localparam MIN_IDX_W = $clog2(MAX_ROW_WEIGHT);
    // 局部常量 C2V_TAG_W：用于校验到变量消息流水标签位宽；按声明类型表示相应值。
    localparam C2V_TAG_W      = 0;
    localparam C2V_STAT_W     = C2V_TAG_W + 2*C2V_MAG_W + MIN_IDX_W + MAX_ROW_WEIGHT;
    // 局部常量 C2V_STAT_DEPTH：用于校验到变量消息树深度；按声明类型表示相应值。
    localparam C2V_STAT_DEPTH = BASE_MAT_ROW * (BLK_SIZE / 2);
    localparam C2V_STAT_AW    = $clog2(C2V_STAT_DEPTH);

    // V2C 临时缓存：用两个 true dual-port BRAM 替代寄存器数组
    localparam V2C_EDGE_AW    = $clog2(MAX_ROW_WEIGHT);
    // 局部常量 V2C_BUF_DEPTH：用于变量到校验消息缓冲区树深度；按声明类型表示相应值。
    localparam V2C_BUF_DEPTH  = 2 * MAX_ROW_WEIGHT;
    // 局部常量 V2C_BUF_AW：用于变量到校验消息缓冲区地址位宽；按声明类型表示相应值。
    localparam V2C_BUF_AW     = $clog2(V2C_BUF_DEPTH);


    localparam S_IDLE       = 3'd0;
    // 局部常量 S_RECEIVE：用于局部量；按声明类型表示相应值。
    localparam S_RECEIVE    = 3'd1;
    // 局部常量 S_LAYER_IDLE：用于层；按声明类型表示相应值。
    localparam S_LAYER_IDLE = 3'd2;
    localparam S_RUN        = 3'd3;
    // 局部常量 S_OUTPUT：用于输出；按声明类型表示相应值。
    localparam S_OUTPUT     = 3'd4;


    // 过程变量 r_state：用于状态；位段[2:0]表示相应值。
    reg [2:0] r_state;
    wire w_out_issue_fire;
    // 连接信号 w_init_hs：用于局部量；按声明类型表示相应值。
    wire w_init_hs;
    // 连接信号 w_layer_hs：用于层；按声明类型表示相应值。
    wire w_layer_hs;
    wire w_layer_accept_run;
    // 连接信号 w_last_wb_row_of_layer：用于末项标志写回校验行层；按声明类型表示相应值。
    wire w_last_wb_row_of_layer;

    // 更新接收就绪 o_init_ready，供下面依赖该量的计算或存储访问使用。
    assign o_init_ready        = (r_state == S_IDLE) || (r_state == S_RECEIVE);
    assign w_init_hs           = i_init_valid && o_init_ready;
    // 更新层接受 w_layer_accept_run，供下面依赖该量的计算或存储访问使用。
    assign w_layer_accept_run  = (r_state == S_RUN) && w_last_wb_row_of_layer && !i_output_start;
    assign o_layer_ready       = (r_state == S_LAYER_IDLE) || w_layer_accept_run;
    // 更新层 w_layer_hs，供下面依赖该量的计算或存储访问使用。
    assign w_layer_hs          = i_layer_valid && o_layer_ready;

    // First iteration ignores RAM; each complete iteration rewrites all active rows.

    // 过程变量 r_base_row：用于校验行；位段[BASE_ROW_AWIDTH-1:0]表示相应值。
    reg [BASE_ROW_AWIDTH-1:0] r_base_row;
    reg [ROWW_W-1:0]          r_row_w;
    // 过程变量 r_col_idx：用于列块索引；位段[COL_WIDTH-1:0]表示相应值。
    reg [COL_WIDTH-1:0]       r_col_idx [0:MAX_ROW_WEIGHT-1];
    // 过程变量 r_shift：用于循环移位；位段[SHIFT_W-1:0]表示相应值。
    reg [SHIFT_W-1:0]         r_shift   [0:MAX_ROW_WEIGHT-1];

    // ====================================================
    // SCAN issue：每拍发 2 个点
    // ====================================================
    reg [SHIFT_W-1:0] r_scan_issue_row_z;
    // 过程变量 r_scan_issue_edge：用于扫描边；位段[ROWW_W-1:0]表示相应值。
    reg [ROWW_W-1:0]  r_scan_issue_edge;
    // 过程变量 r_scan_all_issued：用于扫描；按声明类型表示相应值。
    reg                r_scan_all_issued;
    reg [ZCNT_W-1:0]   r_rows_scanned_done;
    // 过程变量 r_rows_wb_done：用于写回完成；位段[ZCNT_W-1:0]表示相应值。
    reg [ZCNT_W-1:0]   r_rows_wb_done;

    // 连接信号 w_wb_do：用于写回；按声明类型表示相应值。
    wire                  w_wb_do;
    wire                  w_wb_last_pair;
    // 连接信号 w_scan_issue_do：用于扫描；按声明类型表示相应值。
    wire                  w_scan_issue_do;
    // 连接信号 w_scan_issue_next_edge_ext：用于扫描下一项边外信息；位段[ROWW_W:0]表示相应值。
    wire [ROWW_W:0]       w_scan_issue_next_edge_ext;
    wire                  w_scan_issue_pair_done;
    // 连接信号 w_issue_last_req：用于末项标志请求；按声明类型表示相应值。
    wire                  w_issue_last_req;
    wire [ZCNT_W-1:0]     w_rows_wb_done_next;
    // 连接信号 w_scan_issue_rows_ahead：用于扫描；位段[ZCNT_W:0]表示相应值。
    wire [ZCNT_W:0]       w_scan_issue_rows_ahead;
    // 连接信号 w_scan_v2c_window_full：用于扫描变量到校验消息；按声明类型表示相应值。
    wire                  w_scan_v2c_window_full;

    wire [SHIFT_W-1:0]    w_scan_issue_row_z1;
    // 连接信号 w_scan_issue_col：用于扫描列块；位段[COL_WIDTH-1:0]表示相应值。
    wire [COL_WIDTH-1:0]  w_scan_issue_col;
    // 连接信号 w_scan_issue_shift：用于扫描循环移位；位段[SHIFT_W-1:0]表示相应值。
    wire [SHIFT_W-1:0]    w_scan_issue_shift;
    wire [SHIFT_W-1:0]    w_scan_issue_var_z0;
    // 连接信号 w_scan_issue_var_z1：用于扫描；位段[SHIFT_W-1:0]表示相应值。
    wire [SHIFT_W-1:0]    w_scan_issue_var_z1;

    // 连接信号 w_scan_issue_addr0_full：用于扫描；位段[APP_SCALAR_AW-1:0]表示相应值。
    wire [APP_SCALAR_AW-1:0] w_scan_issue_addr0_full;
    wire [APP_SCALAR_AW-1:0] w_scan_issue_addr1_full;
    // 连接信号 w_scan_issue_bank0：用于扫描；位段[APP_BANK_ID_W-1:0]表示相应值。
    wire [APP_BANK_ID_W-1:0] w_scan_issue_bank0;
    // 连接信号 w_scan_issue_bank1：用于扫描；位段[APP_BANK_ID_W-1:0]表示相应值。
    wire [APP_BANK_ID_W-1:0] w_scan_issue_bank1;
    wire [APP_BANK_AW-1:0]   w_scan_issue_addr0_bank;
    // 连接信号 w_scan_issue_addr1_bank：用于扫描存储体；位段[APP_BANK_AW-1:0]表示相应值。
    wire [APP_BANK_AW-1:0]   w_scan_issue_addr1_bank;

    // 连接信号 w_blk_mask：用于块掩码；位段[SHIFT_W-1:0]表示相应值。
    wire [SHIFT_W-1:0] w_blk_mask;

    assign w_rows_wb_done_next = r_rows_wb_done +
                                 ((w_wb_do && w_wb_last_pair) ? {{(ZCNT_W-2){1'b0}}, 2'd2} : {ZCNT_W{1'b0}});
    // 更新扫描 w_scan_issue_rows_ahead，供下面依赖该量的计算或存储访问使用。
    assign w_scan_issue_rows_ahead = {1'b0, {1'b0, r_scan_issue_row_z}} - {1'b0, w_rows_wb_done_next};
    assign w_scan_v2c_window_full  = (w_scan_issue_rows_ahead >= {{(ZCNT_W-2){1'b0}}, 3'd4});
    // 更新扫描 w_scan_issue_do，供下面依赖该量的计算或存储访问使用。
    assign w_scan_issue_do         = (r_state == S_RUN) && !r_scan_all_issued && !w_scan_v2c_window_full;

    // 更新扫描校验行 w_scan_issue_row_z1，供下面依赖该量的计算或存储访问使用。
    assign w_scan_issue_row_z1 = r_scan_issue_row_z + 1'b1;
    assign w_scan_issue_col     = r_col_idx[r_scan_issue_edge];
    // 更新扫描循环移位 w_scan_issue_shift，供下面依赖该量的计算或存储访问使用。
    assign w_scan_issue_shift   = r_shift[r_scan_issue_edge];
    // 更新扫描 w_scan_issue_var_z0，供下面依赖该量的计算或存储访问使用。
    assign w_scan_issue_var_z0  = f_rot_z(r_scan_issue_row_z,  w_scan_issue_shift, w_blk_mask);
    assign w_scan_issue_var_z1  = f_rot_z(w_scan_issue_row_z1, w_scan_issue_shift, w_blk_mask);

    // 更新扫描 w_scan_issue_addr0_full，供下面依赖该量的计算或存储访问使用。
    assign w_scan_issue_addr0_full = f_app_addr_dyn(w_scan_issue_col, w_scan_issue_var_z0);
    // 更新扫描 w_scan_issue_addr1_full，供下面依赖该量的计算或存储访问使用。
    assign w_scan_issue_addr1_full = f_app_addr_dyn(w_scan_issue_col, w_scan_issue_var_z1);
    assign w_scan_issue_bank0      = f_app_bank_id(w_scan_issue_addr0_full);
    // 更新扫描 w_scan_issue_bank1，供下面依赖该量的计算或存储访问使用。
    assign w_scan_issue_bank1      = f_app_bank_id(w_scan_issue_addr1_full);
    // 更新扫描存储体 w_scan_issue_addr0_bank，供下面依赖该量的计算或存储访问使用。
    assign w_scan_issue_addr0_bank = f_app_bank_addr(w_scan_issue_addr0_full);
    assign w_scan_issue_addr1_bank = f_app_bank_addr(w_scan_issue_addr1_full);

    // 更新扫描下一项边外信息 w_scan_issue_next_edge_ext，供下面依赖该量的计算或存储访问使用。
    assign w_scan_issue_next_edge_ext = {1'b0, r_scan_issue_edge} + 1'b1;
    assign w_scan_issue_pair_done     = (w_scan_issue_next_edge_ext >= {1'b0, r_row_w});
    // 更新末项标志请求 w_issue_last_req，供下面依赖该量的计算或存储访问使用。
    assign w_issue_last_req = w_scan_issue_do &&
                              (r_scan_issue_row_z == (w_blk_mask - 1'b1)) &&
                              w_scan_issue_pair_done;

    // ====================================================
    // APP RAM: two 1R1W banks selected by variable-z parity. Adjacent row-z
    // lanes always have opposite parity, so both reads and writes are conflict-free.
    // ====================================================

    // 连接信号 w_app_rd_addr_out：用于后验软值读地址输出；位段[APP_SCALAR_AW-1:0]表示相应值。
    wire [APP_SCALAR_AW-1:0] w_app_rd_addr_out;
    wire [APP_BANK_ID_W-1:0] w_app_rd_bank_out;
    // 连接信号 w_app_rd_addr_out_bank：用于后验软值读地址输出存储体；位段[APP_BANK_AW-1:0]表示相应值。
    wire [APP_BANK_AW-1:0]   w_app_rd_addr_out_bank;

    // 连接信号 w_app_bank0_rd_addr：用于后验软值读地址；位段[APP_BANK_AW-1:0]表示相应值。
    wire [APP_BANK_AW-1:0]   w_app_bank0_rd_addr;
    wire [APP_BANK_AW-1:0]   w_app_bank1_rd_addr;
    // 连接信号 w_app_bank0_rd_data：用于后验软值读数据；位段[APP_W-1:0]表示相应值。
    wire [APP_W-1:0]         w_app_bank0_rd_data;
    // 连接信号 w_app_bank1_rd_data：用于后验软值读数据；位段[APP_W-1:0]表示相应值。
    wire [APP_W-1:0]         w_app_bank1_rd_data;

    wire                     w_app_bank0_wr_en;
    // 连接信号 w_app_bank0_wr_addr：用于后验软值写地址；位段[APP_BANK_AW-1:0]表示相应值。
    wire [APP_BANK_AW-1:0]   w_app_bank0_wr_addr;
    // 连接信号 w_app_bank0_wr_data：用于后验软值写数据；位段[APP_W-1:0]表示相应值。
    wire [APP_W-1:0]         w_app_bank0_wr_data;
    wire                     w_app_bank1_wr_en;
    // 连接信号 w_app_bank1_wr_addr：用于后验软值写地址；位段[APP_BANK_AW-1:0]表示相应值。
    wire [APP_BANK_AW-1:0]   w_app_bank1_wr_addr;
    // 连接信号 w_app_bank1_wr_data：用于后验软值写数据；位段[APP_W-1:0]表示相应值。
    wire [APP_W-1:0]         w_app_bank1_wr_data;
    wire [APP_W-1:0]         w_app_scalar_rd0;
    // 连接信号 w_app_scalar_rd1：用于后验软值；位段[APP_W-1:0]表示相应值。
    wire [APP_W-1:0]         w_app_scalar_rd1;

    reg [APP_BANK_ID_W-1:0]  r_app_scan_rd_bank0;
    // 过程变量 r_app_scan_rd_bank1：用于后验软值扫描读；位段[APP_BANK_ID_W-1:0]表示相应值。
    reg [APP_BANK_ID_W-1:0]  r_app_scan_rd_bank1;
    // 过程变量 r_app_out_rd_bank：用于后验软值输出读存储体；位段[APP_BANK_ID_W-1:0]表示相应值。
    reg [APP_BANK_ID_W-1:0]  r_app_out_rd_bank;

    wire [APP_W-1:0]         w_app_scalar_rd_out;

    // 连接信号 w_app_wr_addr0：用于后验软值写；位段[APP_SCALAR_AW-1:0]表示相应值。
    wire [APP_SCALAR_AW-1:0] w_app_wr_addr0;
    // 连接信号 w_app_wr_data0：用于后验软值写；位段[APP_W-1:0]表示相应值。
    wire [APP_W-1:0]         w_app_wr_data0;
    wire [APP_BANK_ID_W-1:0] w_app_wr_bank0;
    // 连接信号 w_app_wr_addr0_bank：用于后验软值写存储体；位段[APP_BANK_AW-1:0]表示相应值。
    wire [APP_BANK_AW-1:0]   w_app_wr_addr0_bank;

    // 更新后验软值读存储体输出 w_app_rd_bank_out，供下面依赖该量的计算或存储访问使用。
    assign w_app_rd_bank_out      = f_app_bank_id(w_app_rd_addr_out);
    assign w_app_rd_addr_out_bank = f_app_bank_addr(w_app_rd_addr_out);

    // 为后验软值读地址 w_app_bank0_rd_addr 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_app_bank0_rd_addr = (r_state == S_OUTPUT) ?
                                 (!w_app_rd_bank_out ? w_app_rd_addr_out_bank : {APP_BANK_AW{1'b0}}) :
                                 (!w_scan_issue_bank0 ? w_scan_issue_addr0_bank : w_scan_issue_addr1_bank);

    // 为后验软值读地址 w_app_bank1_rd_addr 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_app_bank1_rd_addr = (r_state == S_OUTPUT) ?
                                 (w_app_rd_bank_out ? w_app_rd_addr_out_bank : {APP_BANK_AW{1'b0}}) :
                                 (w_scan_issue_bank0 ? w_scan_issue_addr0_bank : w_scan_issue_addr1_bank);

    assign w_app_scalar_rd0    = r_app_scan_rd_bank0 ? w_app_bank1_rd_data : w_app_bank0_rd_data;
    // 为后验软值 w_app_scalar_rd1 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_app_scalar_rd1    = r_app_scan_rd_bank1 ? w_app_bank1_rd_data : w_app_bank0_rd_data;
    // 为后验软值读输出 w_app_scalar_rd_out 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_app_scalar_rd_out = r_app_out_rd_bank   ? w_app_bank1_rd_data : w_app_bank0_rd_data;

    (* ram_style = "block" *)
    ram_ce #(
        // 子模块端口 DEPTH 连接到 APP_BANK_DEPTH；该连线传递树深度相关信号。
        .DEPTH  (APP_BANK_DEPTH),
        .ADDR_W (APP_BANK_AW),
        // 子模块端口 DATA_W 连接到 APP_W；该连线传递数据位宽相关信号。
        .DATA_W (APP_W)
    ) u_app_ram_bank0 (
        // 子模块端口 clk 连接到 clk；该连线传递时钟相关信号。
        .clk     (clk),
        .rd_en   ((r_state != S_OUTPUT) || w_out_issue_fire),
        // 子模块端口 rd_addr 连接到 w_app_bank0_rd_addr；该连线传递读地址相关信号。
        .rd_addr (w_app_bank0_rd_addr),
        // 子模块端口 rd_data 连接到 w_app_bank0_rd_data；该连线传递读数据相关信号。
        .rd_data (w_app_bank0_rd_data),
        .wr_en   (w_app_bank0_wr_en),
        // 子模块端口 wr_addr 连接到 w_app_bank0_wr_addr；该连线传递写地址相关信号。
        .wr_addr (w_app_bank0_wr_addr),
        // 子模块端口 wr_data 连接到 w_app_bank0_wr_data；该连线传递写数据相关信号。
        .wr_data (w_app_bank0_wr_data)
    );

    (* ram_style = "block" *)
    ram_ce #(
        // 子模块端口 DEPTH 连接到 APP_BANK_DEPTH；该连线传递树深度相关信号。
        .DEPTH  (APP_BANK_DEPTH),
        // 子模块端口 ADDR_W 连接到 APP_BANK_AW；该连线传递地址位宽相关信号。
        .ADDR_W (APP_BANK_AW),
        .DATA_W (APP_W)
    ) u_app_ram_bank1 (
        // 子模块端口 clk 连接到 clk；该连线传递时钟相关信号。
        .clk     (clk),
        // 子模块端口 rd_en 连接到 (r_state != S_OUTPUT) || w_out_issue_fire；该连线传递读使能相关信号。
        .rd_en   ((r_state != S_OUTPUT) || w_out_issue_fire),
        .rd_addr (w_app_bank1_rd_addr),
        // 子模块端口 rd_data 连接到 w_app_bank1_rd_data；该连线传递读数据相关信号。
        .rd_data (w_app_bank1_rd_data),
        .wr_en   (w_app_bank1_wr_en),
        // 子模块端口 wr_addr 连接到 w_app_bank1_wr_addr；该连线传递写地址相关信号。
        .wr_addr (w_app_bank1_wr_addr),
        // 子模块端口 wr_data 连接到 w_app_bank1_wr_data；该连线传递写数据相关信号。
        .wr_data (w_app_bank1_wr_data)
    );

    // ====================================================
    // C2V row-state RAM：也拆成两个 1R1W RAM 实例
    // ====================================================
    wire [C2V_STAT_AW-1:0] w_c2v_stat_rd_addr0;
    // 连接信号 w_c2v_stat_rd_addr1：用于校验到变量消息读；位段[C2V_STAT_AW-1:0]表示相应值。
    wire [C2V_STAT_AW-1:0] w_c2v_stat_rd_addr1;
    // 连接信号 w_c2v_stat_rd0：用于校验到变量消息；位段[C2V_STAT_W-1:0]表示相应值。
    wire [C2V_STAT_W-1:0]  w_c2v_stat_rd0;
    wire [C2V_STAT_W-1:0]  w_c2v_stat_rd1;
    // 连接信号 w_c2v_stat_wr_en0：用于校验到变量消息写；按声明类型表示相应值。
    wire                    w_c2v_stat_wr_en0;
    // 连接信号 w_c2v_stat_wr_en1：用于校验到变量消息写；按声明类型表示相应值。
    wire                    w_c2v_stat_wr_en1;
    wire [C2V_STAT_AW-1:0] w_c2v_stat_wr_addr0;
    // 连接信号 w_c2v_stat_wr_addr1：用于校验到变量消息写；位段[C2V_STAT_AW-1:0]表示相应值。
    wire [C2V_STAT_AW-1:0] w_c2v_stat_wr_addr1;
    // 连接信号 w_c2v_stat_wr_data0：用于校验到变量消息写；位段[C2V_STAT_W-1:0]表示相应值。
    wire [C2V_STAT_W-1:0]  w_c2v_stat_wr_data0;
    wire [C2V_STAT_W-1:0]  w_c2v_stat_wr_data1;

    // 更新校验到变量消息读 w_c2v_stat_rd_addr0，供下面依赖该量的计算或存储访问使用。
    assign w_c2v_stat_rd_addr0 = f_c2v_bank_addr_dyn(r_base_row, r_scan_issue_row_z);
    // 更新校验到变量消息读 w_c2v_stat_rd_addr1，供下面依赖该量的计算或存储访问使用。
    assign w_c2v_stat_rd_addr1 = f_c2v_bank_addr_dyn(r_base_row, w_scan_issue_row_z1);

    (* ram_style = "block" *)
    ram #(
        // 子模块端口 DEPTH 连接到 C2V_STAT_DEPTH；该连线传递树深度相关信号。
        .DEPTH  (C2V_STAT_DEPTH),
        .ADDR_W (C2V_STAT_AW),
        // 子模块端口 DATA_W 连接到 C2V_STAT_W；该连线传递数据位宽相关信号。
        .DATA_W (C2V_STAT_W)
    ) u_c2v_stat_ram0 (
        // 子模块端口 clk 连接到 clk；该连线传递时钟相关信号。
        .clk     (clk),
        .rd_addr (w_c2v_stat_rd_addr0),
        // 子模块端口 rd_data 连接到 w_c2v_stat_rd0；该连线传递读数据相关信号。
        .rd_data (w_c2v_stat_rd0),
        // 子模块端口 wr_en 连接到 w_c2v_stat_wr_en0；该连线传递写使能相关信号。
        .wr_en   (w_c2v_stat_wr_en0),
        .wr_addr (w_c2v_stat_wr_addr0),
        // 子模块端口 wr_data 连接到 w_c2v_stat_wr_data0；该连线传递写数据相关信号。
        .wr_data (w_c2v_stat_wr_data0)
    );

    // 更新局部量 ram_style，供下面依赖该量的计算或存储访问使用。
    (* ram_style = "block" *)
    ram #(
        .DEPTH  (C2V_STAT_DEPTH),
        // 子模块端口 ADDR_W 连接到 C2V_STAT_AW；该连线传递地址位宽相关信号。
        .ADDR_W (C2V_STAT_AW),
        // 子模块端口 DATA_W 连接到 C2V_STAT_W；该连线传递数据位宽相关信号。
        .DATA_W (C2V_STAT_W)
    ) u_c2v_stat_ram1 (
        .clk     (clk),
        // 子模块端口 rd_addr 连接到 w_c2v_stat_rd_addr1；该连线传递读地址相关信号。
        .rd_addr (w_c2v_stat_rd_addr1),
        .rd_data (w_c2v_stat_rd1),
        // 子模块端口 wr_en 连接到 w_c2v_stat_wr_en1；该连线传递写使能相关信号。
        .wr_en   (w_c2v_stat_wr_en1),
        // 子模块端口 wr_addr 连接到 w_c2v_stat_wr_addr1；该连线传递写地址相关信号。
        .wr_addr (w_c2v_stat_wr_addr1),
        .wr_data (w_c2v_stat_wr_data1)
    );

    // ====================================================
    // row-state 解包
    // ====================================================
    // 连接信号 w_rd_min1_n_raw0：用于读最小幅值项数；位段[C2V_MAG_W-1:0]表示相应值。
    wire [C2V_MAG_W-1:0]       w_rd_min1_n_raw0;
    // 连接信号 w_rd_min1_n_raw1：用于读最小幅值项数；位段[C2V_MAG_W-1:0]表示相应值。
    wire [C2V_MAG_W-1:0]       w_rd_min1_n_raw1;
    wire [C2V_MAG_W-1:0]       w_rd_min2_n_raw0;
    // 连接信号 w_rd_min2_n_raw1：用于读次小幅值项数；位段[C2V_MAG_W-1:0]表示相应值。
    wire [C2V_MAG_W-1:0]       w_rd_min2_n_raw1;
    // 连接信号 w_rd_idx_min1_raw0：用于读索引最小幅值；位段[MIN_IDX_W-1:0]表示相应值。
    wire [MIN_IDX_W-1:0]          w_rd_idx_min1_raw0;
    wire [MIN_IDX_W-1:0]          w_rd_idx_min1_raw1;
    // 连接信号 w_rd_sign_mask_raw0：用于读符号掩码；位段[MAX_ROW_WEIGHT-1:0]表示相应值。
    wire [MAX_ROW_WEIGHT-1:0]  w_rd_sign_mask_raw0;
    // 连接信号 w_rd_sign_mask_raw1：用于读符号掩码；位段[MAX_ROW_WEIGHT-1:0]表示相应值。
    wire [MAX_ROW_WEIGHT-1:0]  w_rd_sign_mask_raw1;

    assign w_rd_sign_mask_raw0 = w_c2v_stat_rd0[MAX_ROW_WEIGHT-1:0];
    // 从打包总线提取相应位段形成读符号掩码 w_rd_sign_mask_raw1，位段位置必须与接口打包定义一致。
    assign w_rd_sign_mask_raw1 = w_c2v_stat_rd1[MAX_ROW_WEIGHT-1:0];
    // 从打包总线提取相应位段形成读索引最小幅值 w_rd_idx_min1_raw0，位段位置必须与接口打包定义一致。
    assign w_rd_idx_min1_raw0  = w_c2v_stat_rd0[MAX_ROW_WEIGHT+MIN_IDX_W-1 : MAX_ROW_WEIGHT];
    assign w_rd_idx_min1_raw1  = w_c2v_stat_rd1[MAX_ROW_WEIGHT+MIN_IDX_W-1 : MAX_ROW_WEIGHT];
    // 从打包总线提取相应位段形成读次小幅值项数 w_rd_min2_n_raw0，位段位置必须与接口打包定义一致。
    assign w_rd_min2_n_raw0    = w_c2v_stat_rd0[MAX_ROW_WEIGHT+MIN_IDX_W+C2V_MAG_W-1 : MAX_ROW_WEIGHT+MIN_IDX_W];
    assign w_rd_min2_n_raw1    = w_c2v_stat_rd1[MAX_ROW_WEIGHT+MIN_IDX_W+C2V_MAG_W-1 : MAX_ROW_WEIGHT+MIN_IDX_W];
    // 从打包总线提取相应位段形成读最小幅值项数 w_rd_min1_n_raw0，位段位置必须与接口打包定义一致。
    assign w_rd_min1_n_raw0    = w_c2v_stat_rd0[MAX_ROW_WEIGHT+MIN_IDX_W+2*C2V_MAG_W-1 : MAX_ROW_WEIGHT+MIN_IDX_W+C2V_MAG_W];
    // 从打包总线提取相应位段形成读最小幅值项数 w_rd_min1_n_raw1，位段位置必须与接口打包定义一致。
    assign w_rd_min1_n_raw1    = w_c2v_stat_rd1[MAX_ROW_WEIGHT+MIN_IDX_W+2*C2V_MAG_W-1 : MAX_ROW_WEIGHT+MIN_IDX_W+C2V_MAG_W];

    // ====================================================
    // SCAN 返回元信息（打一拍）
    // ====================================================
    reg               r_scan_ret_valid;
    // 过程变量 r_scan_ret_last_pair：用于扫描末项标志；按声明类型表示相应值。
    reg               r_scan_ret_last_pair;
    // 过程变量 r_scan_ret_row_z：用于扫描校验行；位段[SHIFT_W-1:0]表示相应值。
    reg [SHIFT_W-1:0] r_scan_ret_row_z;
    reg [ROWW_W-1:0]  r_scan_ret_edge;

    // 连接信号 w_run：用于局部量；按声明类型表示相应值。
    wire w_run;

    // 更新局部量 w_run，供下面依赖该量的计算或存储访问使用。
    assign w_run = (r_state == S_RUN);

    // ====================================================
    // 当前扫描行旧状态寄存器
    // ====================================================
    wire w_scan_consume;
    // Every frame starts with zero old C2V, even when BRAM survives reset.
    // Top updates i_iter_cnt only after the final WB of the last layer:
    // all SCAN responses of that iteration have drained before it changes.
    // 连接信号 w_scan_row_state_valid0：用于扫描校验行状态；按声明类型表示相应值。
    wire w_scan_row_state_valid0;
    // 连接信号 w_scan_row_state_valid1：用于扫描校验行状态；按声明类型表示相应值。
    wire w_scan_row_state_valid1;

    assign w_scan_consume          = w_run && r_scan_ret_valid;
    // 更新扫描校验行状态 w_scan_row_state_valid0，供下面依赖该量的计算或存储访问使用。
    assign w_scan_row_state_valid0 = (i_iter_cnt != {ITER_W{1'b0}});
    // 更新扫描校验行状态 w_scan_row_state_valid1，供下面依赖该量的计算或存储访问使用。
    assign w_scan_row_state_valid1 = (i_iter_cnt != {ITER_W{1'b0}});

    wire [C2V_MAG_W-1:0]      w_scan_old_min1_n0;
    // 连接信号 w_scan_old_min1_n1：用于扫描旧值最小幅值；位段[C2V_MAG_W-1:0]表示相应值。
    wire [C2V_MAG_W-1:0]      w_scan_old_min1_n1;
    wire [C2V_MAG_W-1:0]      w_scan_old_min2_n0;
    // 连接信号 w_scan_old_min2_n1：用于扫描旧值次小幅值；位段[C2V_MAG_W-1:0]表示相应值。
    wire [C2V_MAG_W-1:0]      w_scan_old_min2_n1;
    // 连接信号 w_scan_old_idx_min1_0：用于扫描旧值索引最小幅值；位段[MIN_IDX_W-1:0]表示相应值。
    wire [MIN_IDX_W-1:0]         w_scan_old_idx_min1_0;
    wire [MIN_IDX_W-1:0]         w_scan_old_idx_min1_1;
    // 连接信号 w_scan_old_sign_mask0：用于扫描旧值符号；位段[MAX_ROW_WEIGHT-1:0]表示相应值。
    wire [MAX_ROW_WEIGHT-1:0] w_scan_old_sign_mask0;
    // 连接信号 w_scan_old_sign_mask1：用于扫描旧值符号；位段[MAX_ROW_WEIGHT-1:0]表示相应值。
    wire [MAX_ROW_WEIGHT-1:0] w_scan_old_sign_mask1;

    assign w_scan_old_min1_n0 = w_scan_row_state_valid0 ? w_rd_min1_n_raw0 : {C2V_MAG_W{1'b0}};
    // 为扫描旧值最小幅值 w_scan_old_min1_n1 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_scan_old_min1_n1 = w_scan_row_state_valid1 ? w_rd_min1_n_raw1 : {C2V_MAG_W{1'b0}};
    // 为扫描旧值次小幅值 w_scan_old_min2_n0 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_scan_old_min2_n0 = w_scan_row_state_valid0 ? w_rd_min2_n_raw0 : {C2V_MAG_W{1'b0}};
    assign w_scan_old_min2_n1 = w_scan_row_state_valid1 ? w_rd_min2_n_raw1 : {C2V_MAG_W{1'b0}};
    // 为扫描旧值索引最小幅值 w_scan_old_idx_min1_0 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_scan_old_idx_min1_0 = w_scan_row_state_valid0 ? w_rd_idx_min1_raw0 : {ROWW_W{1'b0}};
    // 为扫描旧值索引最小幅值 w_scan_old_idx_min1_1 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_scan_old_idx_min1_1 = w_scan_row_state_valid1 ? w_rd_idx_min1_raw1 : {ROWW_W{1'b0}};
    assign w_scan_old_sign_mask0 = w_scan_row_state_valid0 ? w_rd_sign_mask_raw0 : {MAX_ROW_WEIGHT{1'b0}};
    // 为扫描旧值符号 w_scan_old_sign_mask1 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_scan_old_sign_mask1 = w_scan_row_state_valid1 ? w_rd_sign_mask_raw1 : {MAX_ROW_WEIGHT{1'b0}};

    // ====================================================
    // 双点 SCAN：old_c2v / v2c
    // ====================================================
    // 连接信号 w_old_c2v_recon0：用于旧值校验到变量消息；位段[C2V_W-1:0]表示相应值。
    wire signed [C2V_W-1:0] w_old_c2v_recon0;
    wire signed [C2V_W-1:0] w_old_c2v_recon1;
    // 连接信号 w_scan_app_scalar_s0：用于扫描后验软值；位段[APP_W-1:0]表示相应值。
    wire signed [APP_W-1:0] w_scan_app_scalar_s0;
    wire signed [APP_W-1:0] w_scan_app_scalar_s1;
    // 连接信号 w_scan_v2c0：用于扫描；位段[V2C_W-1:0]表示相应值。
    wire signed [V2C_W-1:0] w_scan_v2c0;
    // 连接信号 w_scan_v2c1：用于扫描；位段[V2C_W-1:0]表示相应值。
    wire signed [V2C_W-1:0] w_scan_v2c1;

    assign w_old_c2v_recon0 = f_rebuild_old_c2v(
        w_scan_old_min1_n0,
        w_scan_old_min2_n0,
        w_scan_old_idx_min1_0,
        w_scan_old_sign_mask0,
        r_scan_ret_edge
    );

    // 更新旧值校验到变量消息 w_old_c2v_recon1，供下面依赖该量的计算或存储访问使用。
    assign w_old_c2v_recon1 = f_rebuild_old_c2v(
        w_scan_old_min1_n1,
        w_scan_old_min2_n1,
        w_scan_old_idx_min1_1,
        w_scan_old_sign_mask1,
        r_scan_ret_edge
    );

    // 更新扫描后验软值 w_scan_app_scalar_s0，供下面依赖该量的计算或存储访问使用。
    assign w_scan_app_scalar_s0 = $signed(w_app_scalar_rd0);
    assign w_scan_app_scalar_s1 = $signed(w_app_scalar_rd1);

    // 更新扫描 w_scan_v2c0，供下面依赖该量的计算或存储访问使用。
    assign w_scan_v2c0 = f_sat_signed_v2c(
                           $signed(w_scan_app_scalar_s0) - $signed(f_sext_c2v_to_v2c(w_old_c2v_recon0))
                         );
    // 更新扫描 w_scan_v2c1，供下面依赖该量的计算或存储访问使用。
    assign w_scan_v2c1 = f_sat_signed_v2c(
                           $signed(w_scan_app_scalar_s1) - $signed(f_sext_c2v_to_v2c(w_old_c2v_recon1))
                         );

    reg              r_scan_sign_parity_acc0;
    // 过程变量 r_scan_sign_parity_acc1：用于扫描符号奇偶；按声明类型表示相应值。
    reg              r_scan_sign_parity_acc1;
    // 过程变量 r_scan_min1_acc0：用于扫描最小幅值；位段[ABS_W-1:0]表示相应值。
    reg [ABS_W-1:0]  r_scan_min1_acc0;
    reg [ABS_W-1:0]  r_scan_min1_acc1;
    // 过程变量 r_scan_min2_acc0：用于扫描次小幅值；位段[ABS_W-1:0]表示相应值。
    reg [ABS_W-1:0]  r_scan_min2_acc0;
    // 过程变量 r_scan_min2_acc1：用于扫描次小幅值；位段[ABS_W-1:0]表示相应值。
    reg [ABS_W-1:0]  r_scan_min2_acc1;
    reg [MIN_IDX_W-1:0] r_scan_idx_min1_acc0;
    // 过程变量 r_scan_idx_min1_acc1：用于扫描索引最小幅值；位段[MIN_IDX_W-1:0]表示相应值。
    reg [MIN_IDX_W-1:0] r_scan_idx_min1_acc1;

    wire              w_scan_sign_parity_s0;
    // 连接信号 w_scan_min1_s0：用于扫描最小幅值；位段[ABS_W-1:0]表示相应值。
    wire [ABS_W-1:0]  w_scan_min1_s0;
    // 连接信号 w_scan_min2_s0：用于扫描次小幅值；位段[ABS_W-1:0]表示相应值。
    wire [ABS_W-1:0]  w_scan_min2_s0;
    wire [MIN_IDX_W-1:0] w_scan_idx_min1_s0;

    // 连接信号 w_scan_sign_parity_s1：用于扫描符号奇偶；按声明类型表示相应值。
    wire              w_scan_sign_parity_s1;
    // 连接信号 w_scan_min1_s1：用于扫描最小幅值；位段[ABS_W-1:0]表示相应值。
    wire [ABS_W-1:0]  w_scan_min1_s1;
    wire [ABS_W-1:0]  w_scan_min2_s1;
    // 连接信号 w_scan_idx_min1_s1：用于扫描索引最小幅值；位段[MIN_IDX_W-1:0]表示相应值。
    wire [MIN_IDX_W-1:0] w_scan_idx_min1_s1;

    // 连接信号 w_scan_min1_norm0：用于扫描最小幅值；位段[C2V_MAG_W-1:0]表示相应值。
    wire [C2V_MAG_W-1:0] w_scan_min1_norm0;
    wire [C2V_MAG_W-1:0] w_scan_min1_norm1;
    // 连接信号 w_scan_min2_norm0：用于扫描次小幅值；位段[C2V_MAG_W-1:0]表示相应值。
    wire [C2V_MAG_W-1:0] w_scan_min2_norm0;
    // 连接信号 w_scan_min2_norm1：用于扫描次小幅值；位段[C2V_MAG_W-1:0]表示相应值。
    wire [C2V_MAG_W-1:0] w_scan_min2_norm1;

    cnu_scan_step_scalar #(
        .V2C_W  (V2C_W),
        // 子模块端口 ROWW_W 连接到 MIN_IDX_W；该连线传递位宽相关信号。
        .ROWW_W (MIN_IDX_W)
    ) u_cnu_scan_step0 (
        .i_edge_idx    (r_scan_ret_edge[MIN_IDX_W-1:0]),
        // 子模块端口 i_v2c 连接到 w_scan_v2c0；该连线传递局部量相关信号。
        .i_v2c         (w_scan_v2c0),
        // 子模块端口 i_sign_parity 连接到 r_scan_sign_parity_acc0；该连线传递符号奇偶相关信号。
        .i_sign_parity (r_scan_sign_parity_acc0),
        .i_min1        (r_scan_min1_acc0),
        // 子模块端口 i_min2 连接到 r_scan_min2_acc0；该连线传递局部量相关信号。
        .i_min2        (r_scan_min2_acc0),
        // 子模块端口 i_idx_min1 连接到 r_scan_idx_min1_acc0；该连线传递索引最小幅值相关信号。
        .i_idx_min1    (r_scan_idx_min1_acc0),
        .o_sign_parity (w_scan_sign_parity_s0),
        // 子模块端口 o_min1 连接到 w_scan_min1_s0；该连线传递局部量相关信号。
        .o_min1        (w_scan_min1_s0),
        // 子模块端口 o_min2 连接到 w_scan_min2_s0；该连线传递局部量相关信号。
        .o_min2        (w_scan_min2_s0),
        .o_idx_min1    (w_scan_idx_min1_s0)
    );

    cnu_scan_step_scalar #(
        // 子模块端口 V2C_W 连接到 V2C_W；该连线传递变量到校验消息位宽相关信号。
        .V2C_W  (V2C_W),
        // 子模块端口 ROWW_W 连接到 MIN_IDX_W；该连线传递位宽相关信号。
        .ROWW_W (MIN_IDX_W)
    ) u_cnu_scan_step1 (
        .i_edge_idx    (r_scan_ret_edge[MIN_IDX_W-1:0]),
        // 子模块端口 i_v2c 连接到 w_scan_v2c1；该连线传递局部量相关信号。
        .i_v2c         (w_scan_v2c1),
        // 子模块端口 i_sign_parity 连接到 r_scan_sign_parity_acc1；该连线传递符号奇偶相关信号。
        .i_sign_parity (r_scan_sign_parity_acc1),
        .i_min1        (r_scan_min1_acc1),
        // 子模块端口 i_min2 连接到 r_scan_min2_acc1；该连线传递局部量相关信号。
        .i_min2        (r_scan_min2_acc1),
        .i_idx_min1    (r_scan_idx_min1_acc1),
        // 子模块端口 o_sign_parity 连接到 w_scan_sign_parity_s1；该连线传递符号奇偶相关信号。
        .o_sign_parity (w_scan_sign_parity_s1),
        // 子模块端口 o_min1 连接到 w_scan_min1_s1；该连线传递局部量相关信号。
        .o_min1        (w_scan_min1_s1),
        .o_min2        (w_scan_min2_s1),
        // 子模块端口 o_idx_min1 连接到 w_scan_idx_min1_s1；该连线传递索引最小幅值相关信号。
        .o_idx_min1    (w_scan_idx_min1_s1)
    );

    // 更新扫描最小幅值 w_scan_min1_norm0，供下面依赖该量的计算或存储访问使用。
    assign w_scan_min1_norm0 = f_norm_mag_nms_adapt(w_scan_min1_s0, i_iter_cnt);
    assign w_scan_min1_norm1 = f_norm_mag_nms_adapt(w_scan_min1_s1, i_iter_cnt);
    // 更新扫描次小幅值 w_scan_min2_norm0，供下面依赖该量的计算或存储访问使用。
    assign w_scan_min2_norm0 = f_norm_mag_nms_adapt(w_scan_min2_s0, i_iter_cnt);
    // 更新扫描次小幅值 w_scan_min2_norm1，供下面依赖该量的计算或存储访问使用。
    assign w_scan_min2_norm1 = f_norm_mag_nms_adapt(w_scan_min2_s1, i_iter_cnt);

    // ====================================================
    // V2C 双 bank 缓存（按 row_z 奇偶）
    // 改为两个 true dual-port BRAM。
    // SCAN 写时：port A 写 edge0，port B 写 edge1；
    // WB 读时：port A 读 edge0，port B 读 edge1。
    // 注意：BRAM 同步读，WB 计算整体延后一拍。
    // ====================================================
    wire [SHIFT_W-1:0]    w_wb_row_cur;
    // 连接信号 w_wb_edge_cur：用于写回边；位段[ROWW_W-1:0]表示相应值。
    wire [ROWW_W-1:0]     w_wb_edge_cur;
    // 连接信号 w_v2c_lane0_scan_addr：用于变量到校验消息扫描地址；位段[V2C_BUF_AW-1:0]表示相应值。
    wire [V2C_BUF_AW-1:0] w_v2c_lane0_scan_addr;
    wire [V2C_BUF_AW-1:0] w_v2c_lane1_scan_addr;
    // 连接信号 w_v2c_lane0_wb_addr：用于变量到校验消息写回地址；位段[V2C_BUF_AW-1:0]表示相应值。
    wire [V2C_BUF_AW-1:0] w_v2c_lane0_wb_addr;
    // 连接信号 w_v2c_lane1_wb_addr：用于变量到校验消息写回地址；位段[V2C_BUF_AW-1:0]表示相应值。
    wire [V2C_BUF_AW-1:0] w_v2c_lane1_wb_addr;
    wire [V2C_W-1:0]      w_v2c_lane0_scan_dout;
    // 连接信号 w_v2c_lane1_scan_dout：用于变量到校验消息扫描；位段[V2C_W-1:0]表示相应值。
    wire [V2C_W-1:0]      w_v2c_lane1_scan_dout;
    wire [V2C_W-1:0]      w_v2c_lane0_wb_dout;
    // 连接信号 w_v2c_lane1_wb_dout：用于变量到校验消息写回；位段[V2C_W-1:0]表示相应值。
    wire [V2C_W-1:0]      w_v2c_lane1_wb_dout;

    // 从打包总线提取相应位段形成变量到校验消息扫描地址 w_v2c_lane0_scan_addr，位段位置必须与接口打包定义一致。
    assign w_v2c_lane0_scan_addr = {r_scan_ret_row_z[1], r_scan_ret_edge[V2C_EDGE_AW-1:0]};
    assign w_v2c_lane1_scan_addr = {r_scan_ret_row_z[1], r_scan_ret_edge[V2C_EDGE_AW-1:0]};
    // 从打包总线提取相应位段形成变量到校验消息写回地址 w_v2c_lane0_wb_addr，位段位置必须与接口打包定义一致。
    assign w_v2c_lane0_wb_addr   = {w_wb_row_cur[1], w_wb_edge_cur[V2C_EDGE_AW-1:0]};
    // 从打包总线提取相应位段形成变量到校验消息写回地址 w_v2c_lane1_wb_addr，位段位置必须与接口打包定义一致。
    assign w_v2c_lane1_wb_addr   = {w_wb_row_cur[1], w_wb_edge_cur[V2C_EDGE_AW-1:0]};

    // Both lanes use identical write/read addresses and enables. One wide SDP RAM.
    wire [2*V2C_W-1:0] w_v2c_pair;
    ram #(.DEPTH(V2C_BUF_DEPTH), .ADDR_W(V2C_BUF_AW), .DATA_W(2*V2C_W)) u_v2c_pair (
        // 子模块端口 clk 连接到 clk), .rd_addr(w_v2c_lane0_wb_addr), .rd_data(w_v2c_pair；该连线传递时钟相关信号。
        .clk(clk), .rd_addr(w_v2c_lane0_wb_addr), .rd_data(w_v2c_pair),
        // 子模块端口 wr_en 连接到 w_scan_consume), .wr_addr(w_v2c_lane0_scan_addr；该连线传递写使能相关信号。
        .wr_en(w_scan_consume), .wr_addr(w_v2c_lane0_scan_addr),
        .wr_data({w_scan_v2c1,w_scan_v2c0})
    );
    // 从打包总线提取相应位段形成变量到校验消息写回 w_v2c_lane0_wb_dout，位段位置必须与接口打包定义一致。
    assign w_v2c_lane0_wb_dout = w_v2c_pair[V2C_W-1:0];
    // 从打包总线提取相应位段形成变量到校验消息写回 w_v2c_lane1_wb_dout，位段位置必须与接口打包定义一致。
    assign w_v2c_lane1_wb_dout = w_v2c_pair[2*V2C_W-1:V2C_W];

    reg                 r_row_sign_parity_b0;
    // 过程变量 r_row_sign_parity_b1：用于校验行符号奇偶；按声明类型表示相应值。
    reg                 r_row_sign_parity_b1;
    // 过程变量 r_row_min1_n_b0：用于校验行最小幅值项数；位段[C2V_MAG_W-1:0]表示相应值。
    reg [C2V_MAG_W-1:0] r_row_min1_n_b0;
    reg [C2V_MAG_W-1:0] r_row_min1_n_b1;
    // 过程变量 r_row_min2_n_b0：用于校验行次小幅值项数；位段[C2V_MAG_W-1:0]表示相应值。
    reg [C2V_MAG_W-1:0] r_row_min2_n_b0;
    reg [C2V_MAG_W-1:0] r_row_min2_n_b1;
    // 过程变量 r_row_idx_min1_b0：用于校验行索引最小幅值；位段[MIN_IDX_W-1:0]表示相应值。
    reg [MIN_IDX_W-1:0]    r_row_idx_min1_b0;
    // 过程变量 r_row_idx_min1_b1：用于校验行索引最小幅值；位段[MIN_IDX_W-1:0]表示相应值。
    reg [MIN_IDX_W-1:0]    r_row_idx_min1_b1;

    // ====================================================
    // WB：每拍处理 2 个点
    // ====================================================
    reg [ROWW_W-1:0] r_wb_edge;
    // 过程变量 r_wb_active：用于写回活动；按声明类型表示相应值。
    reg               r_wb_active;

    // 连接信号 w_wb_start_now：用于写回启动；按声明类型表示相应值。
    wire               w_wb_start_now;
    wire [SHIFT_W-1:0] w_wb_row1_cur;
    // 连接信号 w_wb_next_edge_ext：用于写回下一项边外信息；位段[ROWW_W:0]表示相应值。
    wire [ROWW_W:0]    w_wb_next_edge_ext;
    // 连接信号 w_wb_col_idx：用于写回列块索引；位段[COL_WIDTH-1:0]表示相应值。
    wire [COL_WIDTH-1:0] w_wb_col_idx;
    wire [SHIFT_W-1:0] w_wb_shift;
    // 连接信号 w_wb_var_z0：用于写回；位段[SHIFT_W-1:0]表示相应值。
    wire [SHIFT_W-1:0] w_wb_var_z0;
    // 连接信号 w_wb_var_z1：用于写回；位段[SHIFT_W-1:0]表示相应值。
    wire [SHIFT_W-1:0] w_wb_var_z1;
    wire [APP_SCALAR_AW-1:0] w_wb_addr0_full;
    // 连接信号 w_wb_addr1_full：用于写回；位段[APP_SCALAR_AW-1:0]表示相应值。
    wire [APP_SCALAR_AW-1:0] w_wb_addr1_full;



    assign w_wb_start_now = (r_state == S_RUN) && !r_wb_active && (r_rows_scanned_done > r_rows_wb_done);
    // 更新写回 w_wb_do，供下面依赖该量的计算或存储访问使用。
    assign w_wb_do        = (r_state == S_RUN) && (r_wb_active || w_wb_start_now);
    // 从打包总线提取相应位段形成写回校验行 w_wb_row_cur，位段位置必须与接口打包定义一致。
    assign w_wb_row_cur   = r_rows_wb_done[SHIFT_W-1:0];
    assign w_wb_row1_cur  = w_wb_row_cur + 1'b1;
    // 为写回边 w_wb_edge_cur 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_wb_edge_cur  = w_wb_start_now ? {ROWW_W{1'b0}} : r_wb_edge;
    // 更新写回下一项边外信息 w_wb_next_edge_ext，供下面依赖该量的计算或存储访问使用。
    assign w_wb_next_edge_ext = {1'b0, w_wb_edge_cur} + 1'b1;
    assign w_wb_last_pair = (w_wb_next_edge_ext >= {1'b0, r_row_w});

    // 更新块掩码 w_blk_mask，供下面依赖该量的计算或存储访问使用。
    assign w_blk_mask   = f_blk_mask(i_mode_blk_size);
    // 更新写回列块索引 w_wb_col_idx，供下面依赖该量的计算或存储访问使用。
    assign w_wb_col_idx = r_col_idx[w_wb_edge_cur];
    assign w_wb_shift   = r_shift[w_wb_edge_cur];
    // 更新写回 w_wb_var_z0，供下面依赖该量的计算或存储访问使用。
    assign w_wb_var_z0  = f_rot_z(w_wb_row_cur,  w_wb_shift, w_blk_mask);
    // 更新写回 w_wb_var_z1，供下面依赖该量的计算或存储访问使用。
    assign w_wb_var_z1  = f_rot_z(w_wb_row1_cur, w_wb_shift, w_blk_mask);
    assign w_wb_addr0_full = f_app_addr_dyn(w_wb_col_idx, w_wb_var_z0);
    // 更新写回 w_wb_addr1_full，供下面依赖该量的计算或存储访问使用。
    assign w_wb_addr1_full = f_app_addr_dyn(w_wb_col_idx, w_wb_var_z1);

    // V2C BRAM 端口控制
    // WB issue -> WB calc pipeline，用于对齐 V2C BRAM 同步读数据
    reg                         r_wb_calc_valid;
    // 过程变量 r_wb_calc_last_pair：用于写回末项标志；按声明类型表示相应值。
    reg                         r_wb_calc_last_pair;
    reg                         r_wb_calc_start_pair;
    // 过程变量 r_wb_calc_row_cur：用于写回校验行；位段[SHIFT_W-1:0]表示相应值。
    reg [SHIFT_W-1:0]           r_wb_calc_row_cur;
    reg [SHIFT_W-1:0]           r_wb_calc_row1_cur;
    // 过程变量 r_wb_calc_edge：用于写回边；位段[ROWW_W-1:0]表示相应值。
    reg [ROWW_W-1:0]            r_wb_calc_edge;
    // 过程变量 r_wb_calc_addr0_full：用于写回；位段[APP_SCALAR_AW-1:0]表示相应值。
    reg [APP_SCALAR_AW-1:0]     r_wb_calc_addr0_full;
    reg [APP_SCALAR_AW-1:0]     r_wb_calc_addr1_full;
    // 过程变量 r_wb_calc_sign_parity0：用于写回符号；按声明类型表示相应值。
    reg                         r_wb_calc_sign_parity0;
    // 过程变量 r_wb_calc_sign_parity1：用于写回符号；按声明类型表示相应值。
    reg                         r_wb_calc_sign_parity1;
    reg [C2V_MAG_W-1:0]         r_wb_calc_min1_n0;
    // 过程变量 r_wb_calc_min1_n1：用于写回最小幅值；位段[C2V_MAG_W-1:0]表示相应值。
    reg [C2V_MAG_W-1:0]         r_wb_calc_min1_n1;
    // 过程变量 r_wb_calc_min2_n0：用于写回次小幅值；位段[C2V_MAG_W-1:0]表示相应值。
    reg [C2V_MAG_W-1:0]         r_wb_calc_min2_n0;
    reg [C2V_MAG_W-1:0]         r_wb_calc_min2_n1;
    // 过程变量 r_wb_calc_idx_min1_0：用于写回索引最小幅值；位段[MIN_IDX_W-1:0]表示相应值。
    reg [MIN_IDX_W-1:0]            r_wb_calc_idx_min1_0;
    // 过程变量 r_wb_calc_idx_min1_1：用于写回索引最小幅值；位段[MIN_IDX_W-1:0]表示相应值。
    reg [MIN_IDX_W-1:0]            r_wb_calc_idx_min1_1;

    wire signed [V2C_W-1:0]     w_wb_v2c_sel0;
    // 连接信号 w_wb_v2c_sel1：用于写回变量到校验消息；位段[V2C_W-1:0]表示相应值。
    wire signed [V2C_W-1:0]     w_wb_v2c_sel1;

    // 更新写回变量到校验消息 w_wb_v2c_sel0，供下面依赖该量的计算或存储访问使用。
    assign w_wb_v2c_sel0 = $signed(w_v2c_lane0_wb_dout);
    assign w_wb_v2c_sel1 = $signed(w_v2c_lane1_wb_dout);

    // 连接信号 w_new_c2v_scalar0：用于新值校验到变量消息；位段[C2V_W-1:0]表示相应值。
    wire signed [C2V_W-1:0] w_new_c2v_scalar0;
    wire signed [C2V_W-1:0] w_new_c2v_scalar1;
    // 连接信号 w_new_app_scalar0：用于新值后验软值；位段[APP_W-1:0]表示相应值。
    wire signed [APP_W-1:0] w_new_app_scalar0;
    // 连接信号 w_new_app_scalar1：用于新值后验软值；位段[APP_W-1:0]表示相应值。
    wire signed [APP_W-1:0] w_new_app_scalar1;

    cnu_wb_scalar #(
        .C2V_W  (C2V_W),
        // 子模块端口 ROWW_W 连接到 MIN_IDX_W；该连线传递位宽相关信号。
        .ROWW_W (MIN_IDX_W)
    ) u_cnu_wb_scalar0 (
        // 子模块端口 i_edge_idx 连接到 r_wb_calc_edge[MIN_IDX_W-1:0]；该连线传递边索引相关信号。
        .i_edge_idx    (r_wb_calc_edge[MIN_IDX_W-1:0]),
        .i_v2c_sign    (w_wb_v2c_sel0[V2C_W-1]),
        // 子模块端口 i_sign_parity 连接到 r_wb_calc_sign_parity0；该连线传递符号奇偶相关信号。
        .i_sign_parity (r_wb_calc_sign_parity0),
        // 子模块端口 i_min1_n 连接到 r_wb_calc_min1_n0；该连线传递最小幅值项数相关信号。
        .i_min1_n      (r_wb_calc_min1_n0),
        .i_min2_n      (r_wb_calc_min2_n0),
        // 子模块端口 i_idx_min1 连接到 r_wb_calc_idx_min1_0；该连线传递索引最小幅值相关信号。
        .i_idx_min1    (r_wb_calc_idx_min1_0),
        // 子模块端口 o_new_c2v 连接到 w_new_c2v_scalar0；该连线传递新值校验到变量消息相关信号。
        .o_new_c2v     (w_new_c2v_scalar0)
    );

    cnu_wb_scalar #(
        .C2V_W  (C2V_W),
        // 子模块端口 ROWW_W 连接到 MIN_IDX_W；该连线传递位宽相关信号。
        .ROWW_W (MIN_IDX_W)
    ) u_cnu_wb_scalar1 (
        // 子模块端口 i_edge_idx 连接到 r_wb_calc_edge[MIN_IDX_W-1:0]；该连线传递边索引相关信号。
        .i_edge_idx    (r_wb_calc_edge[MIN_IDX_W-1:0]),
        .i_v2c_sign    (w_wb_v2c_sel1[V2C_W-1]),
        // 子模块端口 i_sign_parity 连接到 r_wb_calc_sign_parity1；该连线传递符号奇偶相关信号。
        .i_sign_parity (r_wb_calc_sign_parity1),
        .i_min1_n      (r_wb_calc_min1_n1),
        // 子模块端口 i_min2_n 连接到 r_wb_calc_min2_n1；该连线传递次小幅值项数相关信号。
        .i_min2_n      (r_wb_calc_min2_n1),
        // 子模块端口 i_idx_min1 连接到 r_wb_calc_idx_min1_1；该连线传递索引最小幅值相关信号。
        .i_idx_min1    (r_wb_calc_idx_min1_1),
        .o_new_c2v     (w_new_c2v_scalar1)
    );

    // 更新新值后验软值 w_new_app_scalar0，供下面依赖该量的计算或存储访问使用。
    assign w_new_app_scalar0 = f_sat_signed_app(
                                $signed(w_wb_v2c_sel0) + $signed(f_sext_c2v_to_app(w_new_c2v_scalar0))
                              );
    // 更新新值后验软值 w_new_app_scalar1，供下面依赖该量的计算或存储访问使用。
    assign w_new_app_scalar1 = f_sat_signed_app(
                                $signed(w_wb_v2c_sel1) + $signed(f_sext_c2v_to_app(w_new_c2v_scalar1))
                              );

    reg  [MAX_ROW_WEIGHT-1:0] r_wb_sign_mask_acc0;
    // 过程变量 r_wb_sign_mask_acc1：用于写回符号掩码；位段[MAX_ROW_WEIGHT-1:0]表示相应值。
    reg  [MAX_ROW_WEIGHT-1:0] r_wb_sign_mask_acc1;
    // 连接信号 w_wb_edge_onehot：用于写回边；位段[MAX_ROW_WEIGHT-1:0]表示相应值。
    wire [MAX_ROW_WEIGHT-1:0] w_wb_edge_onehot;
    wire [MAX_ROW_WEIGHT-1:0] w_wb_sign_mask_base0;
    // 连接信号 w_wb_sign_mask_base1：用于写回符号掩码；位段[MAX_ROW_WEIGHT-1:0]表示相应值。
    wire [MAX_ROW_WEIGHT-1:0] w_wb_sign_mask_base1;
    // 连接信号 w_wb_sign_mask_n0：用于写回符号掩码；位段[MAX_ROW_WEIGHT-1:0]表示相应值。
    wire [MAX_ROW_WEIGHT-1:0] w_wb_sign_mask_n0;
    wire [MAX_ROW_WEIGHT-1:0] w_wb_sign_mask_n1;

    // 更新写回边 w_wb_edge_onehot，供下面依赖该量的计算或存储访问使用。
    assign w_wb_edge_onehot = {{(MAX_ROW_WEIGHT-1){1'b0}}, 1'b1} << r_wb_calc_edge;
    // 更新写回符号掩码 w_wb_sign_mask_base0，供下面依赖该量的计算或存储访问使用。
    assign w_wb_sign_mask_base0 = r_wb_sign_mask_acc0;
    assign w_wb_sign_mask_base1 = r_wb_sign_mask_acc1;
    // 更新写回符号掩码 w_wb_sign_mask_n0，供下面依赖该量的计算或存储访问使用。
    assign w_wb_sign_mask_n0 = (w_wb_sign_mask_base0 & ~w_wb_edge_onehot) |
                               ({MAX_ROW_WEIGHT{w_new_c2v_scalar0[C2V_W-1]}} & w_wb_edge_onehot);
    assign w_wb_sign_mask_n1 = (w_wb_sign_mask_base1 & ~w_wb_edge_onehot) |
                               ({MAX_ROW_WEIGHT{w_new_c2v_scalar1[C2V_W-1]}} & w_wb_edge_onehot);

    // 更新校验到变量消息写 w_c2v_stat_wr_en0，供下面依赖该量的计算或存储访问使用。
    assign w_c2v_stat_wr_en0   = r_wb_calc_valid && r_wb_calc_last_pair;
    // 更新校验到变量消息写 w_c2v_stat_wr_en1，供下面依赖该量的计算或存储访问使用。
    assign w_c2v_stat_wr_en1   = r_wb_calc_valid && r_wb_calc_last_pair;
    assign w_c2v_stat_wr_addr0 = f_c2v_bank_addr_dyn(r_base_row, r_wb_calc_row_cur);
    // 更新校验到变量消息写 w_c2v_stat_wr_addr1，供下面依赖该量的计算或存储访问使用。
    assign w_c2v_stat_wr_addr1 = f_c2v_bank_addr_dyn(r_base_row, r_wb_calc_row1_cur);
    // 更新校验到变量消息写 w_c2v_stat_wr_data0，供下面依赖该量的计算或存储访问使用。
    assign w_c2v_stat_wr_data0 = {r_wb_calc_min1_n0, r_wb_calc_min2_n0, r_wb_calc_idx_min1_0, w_wb_sign_mask_n0};
    assign w_c2v_stat_wr_data1 = {r_wb_calc_min1_n1, r_wb_calc_min2_n1, r_wb_calc_idx_min1_1, w_wb_sign_mask_n1};

    // ====================================================
    // APP 写控制：通过两个 bank RAM 分流，不使用 2R2W RAM
    // ====================================================
    // 为后验软值写 w_app_wr_addr0 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_app_wr_addr0 = w_init_hs ? f_app_addr_dyn(i_init_blk_addr, i_init_z_addr) : r_wb_calc_addr0_full;
    // 为后验软值写 w_app_wr_data0 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_app_wr_data0 = w_init_hs ? f_sat_signed_app($signed({i_init_app[APP_W-1], i_init_app})) : w_new_app_scalar0;
    assign w_app_wr_bank0 = f_app_bank_id(w_app_wr_addr0);
    // 更新后验软值写存储体 w_app_wr_addr0_bank，供下面依赖该量的计算或存储访问使用。
    assign w_app_wr_addr0_bank = f_app_bank_addr(w_app_wr_addr0);

    // 为后验软值写使能 w_app_bank0_wr_en 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_app_bank0_wr_en = w_init_hs ? !w_app_wr_bank0 : r_wb_calc_valid;
    assign w_app_bank0_wr_addr = w_init_hs ? w_app_wr_addr0_bank :
                                 (!f_app_bank_id(r_wb_calc_addr0_full) ?
                                  f_app_bank_addr(r_wb_calc_addr0_full) :
                                  f_app_bank_addr(r_wb_calc_addr1_full));
    // 为后验软值写数据 w_app_bank0_wr_data 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_app_bank0_wr_data = w_init_hs ? w_app_wr_data0 :
                                 (!f_app_bank_id(r_wb_calc_addr0_full) ?
                                  w_new_app_scalar0 :
                                  w_new_app_scalar1);

    assign w_app_bank1_wr_en = w_init_hs ? w_app_wr_bank0 : r_wb_calc_valid;
    // 为后验软值写地址 w_app_bank1_wr_addr 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_app_bank1_wr_addr = w_init_hs ? w_app_wr_addr0_bank :
                                 (f_app_bank_id(r_wb_calc_addr0_full) ?
                                  f_app_bank_addr(r_wb_calc_addr0_full) :
                                  f_app_bank_addr(r_wb_calc_addr1_full));
    // 为后验软值写数据 w_app_bank1_wr_data 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_app_bank1_wr_data = w_init_hs ? w_app_wr_data0 :
                                 (f_app_bank_id(r_wb_calc_addr0_full) ?
                                  w_new_app_scalar0 :
                                  w_new_app_scalar1);

    // ====================================================
    // layer done
    // ====================================================
    assign w_last_wb_row_of_layer = r_wb_calc_valid &&
                                r_wb_calc_last_pair &&
                                (r_wb_calc_row1_cur == w_blk_mask);
    // 更新层完成 o_layer_done，供下面依赖该量的计算或存储访问使用。
    assign o_layer_done = (r_state == S_RUN) && w_last_wb_row_of_layer;

    // ====================================================
    // OUTPUT：保持单点输出
    // ====================================================
    // 过程变量 r_out_issue_col：用于输出列块；位段[APP_RAM_AW-1:0]表示相应值。
    reg [APP_RAM_AW-1:0] r_out_issue_col;
    reg [SHIFT_W-1:0]    r_out_issue_z;
    // 过程变量 r_out_issue_done：用于输出完成；按声明类型表示相应值。
    reg                  r_out_issue_done;
    // 过程变量 r_out_pending：用于输出待合并部分和；按声明类型表示相应值。
    reg                  r_out_pending;
    reg                  r_out_pending_last_scalar;
    // 过程变量 r_out_valid：用于输出有效标志；按声明类型表示相应值。
    reg                  r_out_valid;
    // 过程变量 r_out_last：用于输出末项标志；按声明类型表示相应值。
    reg                  r_out_last;
    reg [APP_W-1:0]      r_out_code_data_app;

    // 连接信号 w_out_accept：用于输出接受；按声明类型表示相应值。
    wire                 w_out_accept;
    // 连接信号 w_out_issue_last_scalar：用于输出末项标志；按声明类型表示相应值。
    wire                 w_out_issue_last_scalar;
    wire                 w_output_done;

    // 更新输出接受 w_out_accept，供下面依赖该量的计算或存储访问使用。
    assign w_out_accept = (r_state == S_OUTPUT) && r_out_valid && i_code_ready;
    // Two elastic stages: BRAM output/pending, then the external output register.
    // Hold BRAM data and its bank/last metadata until the output stage can accept it.
    wire w_out_transfer;
    // 更新输出 w_out_transfer，供下面依赖该量的计算或存储访问使用。
    assign w_out_transfer = (r_state == S_OUTPUT) && r_out_pending &&
                            (!r_out_valid || i_code_ready);
    // 更新输出 w_out_issue_fire，供下面依赖该量的计算或存储访问使用。
    assign w_out_issue_fire = (r_state == S_OUTPUT) && !r_out_issue_done &&
                              (!r_out_pending || w_out_transfer);
    assign w_out_issue_last_scalar = (r_out_issue_col == BASE_MAT_COL - 1) &&
                                 (r_out_issue_z   == w_blk_mask);
    // 更新后验软值读地址输出 w_app_rd_addr_out，供下面依赖该量的计算或存储访问使用。
    assign w_app_rd_addr_out = f_app_addr_dyn(r_out_issue_col, r_out_issue_z);

    // 为码字有效标志 o_code_valid 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign o_code_valid    = (r_state == S_OUTPUT) ? r_out_valid : 1'b0;
    assign o_code_last     = (r_state == S_OUTPUT) ? r_out_last  : 1'b0;
    // 为码字数据后验软值 o_code_data_app 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign o_code_data_app = (r_state == S_OUTPUT) ? r_out_code_data_app : {APP_W{1'b0}};

    // 更新输出完成 w_output_done，供下面依赖该量的计算或存储访问使用。
    assign w_output_done = (r_state == S_OUTPUT) && r_out_valid && i_code_ready && r_out_last;
    assign o_output_done = w_output_done;

    // ====================================================
    // 主状态机
    // ====================================================
    always @(posedge clk or negedge rst_n) begin
        // 检查对象或本分支的前提，条件为 !rst_n；不满足后续要求时不继续使用对应数据。
        if (!rst_n) begin
            // 安排状态 r_state 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_state <= S_IDLE;
        end
        else begin
            // 按当前状态或模式选择唯一处理分支；默认分支处理未列出的取值。
            case (r_state)
                // S_IDLE阶段：处理局部量相关操作；转移条件以下面的握手及完成标志为准。
                S_IDLE: begin
                    if (w_init_hs) begin
                        // 仅在 i_init_last 成立时进入下面分支，决定末项标志的处理路径。
                        if (i_init_last)
                            r_state <= S_LAYER_IDLE;
                        // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
                        else
                            // 安排状态 r_state 的非阻塞更新；右侧使用本次过程求值时的数据。
                            r_state <= S_RECEIVE;
                    end
                end

                S_RECEIVE: begin
                    // 仅在 w_init_hs && i_init_last 成立时进入下面分支，决定末项标志的处理路径。
                    if (w_init_hs && i_init_last)
                        // 安排状态 r_state 的非阻塞更新；右侧使用本次过程求值时的数据。
                        r_state <= S_LAYER_IDLE;
                end

                S_LAYER_IDLE: begin
                    // 仅在 i_output_start 成立时进入下面分支，决定输出启动的处理路径。
                    if (i_output_start)
                        // 安排状态 r_state 的非阻塞更新；右侧使用本次过程求值时的数据。
                        r_state <= S_OUTPUT;
                    else if (w_layer_hs)
                        // 安排状态 r_state 的非阻塞更新；右侧使用本次过程求值时的数据。
                        r_state <= S_RUN;
                end

                // S_RUN阶段：处理局部量相关操作；转移条件以下面的握手及完成标志为准。
                S_RUN: begin
                    if (w_last_wb_row_of_layer) begin
                        // 仅在 i_output_start 成立时进入下面分支，决定输出启动的处理路径。
                        if (i_output_start)
                            // 安排状态 r_state 的非阻塞更新；右侧使用本次过程求值时的数据。
                            r_state <= S_OUTPUT;
                        else if (w_layer_hs)
                            // 安排状态 r_state 的非阻塞更新；右侧使用本次过程求值时的数据。
                            r_state <= S_RUN;
                        else
                            // 安排状态 r_state 的非阻塞更新；右侧使用本次过程求值时的数据。
                            r_state <= S_LAYER_IDLE;
                    end
                end

                // S_OUTPUT阶段：处理输出相关操作；转移条件以下面的握手及完成标志为准。
                S_OUTPUT: begin
                    if (w_output_done)
                        // 安排状态 r_state 的非阻塞更新；右侧使用本次过程求值时的数据。
                        r_state <= S_IDLE;
                end

                default: begin
                    // 安排状态 r_state 的非阻塞更新；右侧使用本次过程求值时的数据。
                    r_state <= S_IDLE;
                end
            endcase
        end
    end

    // ====================================================
    // epoch
    // ====================================================

    // ====================================================
    // layer 配置锁存
    // ====================================================
    integer i_cfg_col;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    integer i_cfg_shift;

    always @(posedge clk or negedge rst_n) begin
        // 检查对象或本分支的前提，条件为 !rst_n；不满足后续要求时不继续使用对应数据。
        if (!rst_n)
            r_base_row <= {BASE_ROW_AWIDTH{1'b0}};
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            // 安排校验行 r_base_row 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_base_row <= i_base_row_addr;
    end

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 安排校验行 r_row_w 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_row_w <= {ROWW_W{1'b0}};
        else if (w_layer_hs)
            // 安排校验行 r_row_w 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_row_w <= i_row_w;
    end

    always @(posedge clk) begin
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        if (w_layer_hs) begin
            for (i_cfg_col = 0; i_cfg_col < MAX_ROW_WEIGHT; i_cfg_col = i_cfg_col + 1)
                // 安排列块索引 r_col_idx[i_cfg_col] 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_col_idx[i_cfg_col] <= i_col_idx_flat[(MAX_ROW_WEIGHT-1-i_cfg_col)*COL_WIDTH +: COL_WIDTH];
        end
    end

    always @(posedge clk) begin
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        if (w_layer_hs) begin
            for (i_cfg_shift = 0; i_cfg_shift < MAX_ROW_WEIGHT; i_cfg_shift = i_cfg_shift + 1)
                // 安排循环移位 r_shift[i_cfg_shift] 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_shift[i_cfg_shift] <= i_shift_flat[(MAX_ROW_WEIGHT-1-i_cfg_shift)*SHIFT_W +: SHIFT_W];
        end
    end

    // ====================================================
    // SCAN issue 指针
    // ====================================================
    always @(posedge clk or negedge rst_n) begin
        // 检查对象或本分支的前提，条件为 !rst_n；不满足后续要求时不继续使用对应数据。
        if (!rst_n)
            r_scan_issue_row_z <= {SHIFT_W{1'b0}};
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            // 安排扫描校验行 r_scan_issue_row_z 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_scan_issue_row_z <= {SHIFT_W{1'b0}};
        else if (w_scan_issue_do && w_scan_issue_pair_done)
            // 安排扫描校验行 r_scan_issue_row_z 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_scan_issue_row_z <= r_scan_issue_row_z + 2'd2;
    end

    always @(posedge clk or negedge rst_n) begin
        // 检查对象或本分支的前提，条件为 !rst_n；不满足后续要求时不继续使用对应数据。
        if (!rst_n)
            r_scan_issue_edge <= {ROWW_W{1'b0}};
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            r_scan_issue_edge <= {ROWW_W{1'b0}};
        // 仅在 w_scan_issue_do 成立时进入下面分支，决定扫描的处理路径。
        else if (w_scan_issue_do) begin
            // 仅在 w_scan_issue_pair_done 成立时进入下面分支，决定扫描完成的处理路径。
            if (w_scan_issue_pair_done)
                r_scan_issue_edge <= {ROWW_W{1'b0}};
            // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
            else
                // 安排扫描边 r_scan_issue_edge 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_scan_issue_edge <= r_scan_issue_edge + 1'b1;
        end
    end

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 把扫描 r_scan_all_issued 置为初始零值或空值，避免沿用未准备的状态。
            r_scan_all_issued <= 1'b0;
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            r_scan_all_issued <= 1'b0;
        // 仅在 w_issue_last_req 成立时进入下面分支，决定末项标志请求的处理路径。
        else if (w_issue_last_req)
            // 安排扫描 r_scan_all_issued 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_scan_all_issued <= 1'b1;
    end

    // ====================================================
    // SCAN 返回元信息
    // ====================================================
    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 把扫描有效标志 r_scan_ret_valid 置为初始零值或空值，避免沿用未准备的状态。
            r_scan_ret_valid <= 1'b0;
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            r_scan_ret_valid <= 1'b0;
        // 仅在 w_run 成立时进入下面分支，决定分支条件的处理路径。
        else if (w_run)
            r_scan_ret_valid <= w_scan_issue_do;
        // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
        else
            // 把扫描有效标志 r_scan_ret_valid 置为初始零值或空值，避免沿用未准备的状态。
            r_scan_ret_valid <= 1'b0;
    end

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 把扫描末项标志 r_scan_ret_last_pair 置为初始零值或空值，避免沿用未准备的状态。
            r_scan_ret_last_pair <= 1'b0;
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            r_scan_ret_last_pair <= 1'b0;
        // 仅在 w_scan_issue_do 成立时进入下面分支，决定扫描的处理路径。
        else if (w_scan_issue_do)
            // 安排扫描末项标志 r_scan_ret_last_pair 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_scan_ret_last_pair <= w_scan_issue_pair_done;
        else if (!w_run)
            // 把扫描末项标志 r_scan_ret_last_pair 置为初始零值或空值，避免沿用未准备的状态。
            r_scan_ret_last_pair <= 1'b0;
    end

    always @(posedge clk or negedge rst_n) begin
        // 检查对象或本分支的前提，条件为 !rst_n；不满足后续要求时不继续使用对应数据。
        if (!rst_n)
            r_scan_ret_row_z <= {SHIFT_W{1'b0}};
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            // 安排扫描校验行 r_scan_ret_row_z 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_scan_ret_row_z <= {SHIFT_W{1'b0}};
        else if (w_scan_issue_do)
            // 安排扫描校验行 r_scan_ret_row_z 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_scan_ret_row_z <= r_scan_issue_row_z;
    end

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 安排扫描边 r_scan_ret_edge 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_scan_ret_edge <= {ROWW_W{1'b0}};
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            r_scan_ret_edge <= {ROWW_W{1'b0}};
        // 仅在 w_scan_issue_do 成立时进入下面分支，决定扫描的处理路径。
        else if (w_scan_issue_do)
            // 安排扫描边 r_scan_ret_edge 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_scan_ret_edge <= r_scan_issue_edge;
    end


    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 安排后验软值扫描读 r_app_scan_rd_bank0 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_app_scan_rd_bank0 <= {APP_BANK_ID_W{1'b0}};
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            r_app_scan_rd_bank0 <= {APP_BANK_ID_W{1'b0}};
        // 仅在 w_scan_issue_do 成立时进入下面分支，决定扫描的处理路径。
        else if (w_scan_issue_do)
            // 安排后验软值扫描读 r_app_scan_rd_bank0 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_app_scan_rd_bank0 <= w_scan_issue_bank0;
    end

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 安排后验软值扫描读 r_app_scan_rd_bank1 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_app_scan_rd_bank1 <= {APP_BANK_ID_W{1'b0}};
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            r_app_scan_rd_bank1 <= {APP_BANK_ID_W{1'b0}};
        // 仅在 w_scan_issue_do 成立时进入下面分支，决定扫描的处理路径。
        else if (w_scan_issue_do)
            r_app_scan_rd_bank1 <= w_scan_issue_bank1;
    end

    always @(posedge clk or negedge rst_n) begin
        // 检查对象或本分支的前提，条件为 !rst_n；不满足后续要求时不继续使用对应数据。
        if (!rst_n)
            // 安排后验软值输出读存储体 r_app_out_rd_bank 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_app_out_rd_bank <= {APP_BANK_ID_W{1'b0}};
        else if (i_output_start)
            // 安排后验软值输出读存储体 r_app_out_rd_bank 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_app_out_rd_bank <= {APP_BANK_ID_W{1'b0}};
        // 仅在 w_out_issue_fire 成立时进入下面分支，决定输出的处理路径。
        else if (w_out_issue_fire)
            r_app_out_rd_bank <= w_app_rd_bank_out;
    end

    // ====================================================
    // 旧状态寄存器：每条展开行的 edge0 pair 消费时锁存
    // ====================================================
    // ====================================================
    // 当前扫描行统计累加器
    // ====================================================
    always @(posedge clk) begin
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        if (w_layer_hs)
            begin
                // 把扫描符号奇偶 r_scan_sign_parity_acc0 置为初始零值或空值，避免沿用未准备的状态。
                r_scan_sign_parity_acc0 <= 1'b0;
                r_scan_sign_parity_acc1 <= 1'b0;
            end
        // 仅在 w_scan_consume 成立时进入下面分支，决定扫描的处理路径。
        else if (w_scan_consume) begin
            // 仅在 r_scan_ret_last_pair 成立时进入下面分支，决定扫描末项标志的处理路径。
            if (r_scan_ret_last_pair)
                begin
                    r_scan_sign_parity_acc0 <= 1'b0;
                    // 把扫描符号奇偶 r_scan_sign_parity_acc1 置为初始零值或空值，避免沿用未准备的状态。
                    r_scan_sign_parity_acc1 <= 1'b0;
                end
            else begin
                // 安排扫描符号奇偶 r_scan_sign_parity_acc0 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_scan_sign_parity_acc0 <= w_scan_sign_parity_s0;
                // 安排扫描符号奇偶 r_scan_sign_parity_acc1 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_scan_sign_parity_acc1 <= w_scan_sign_parity_s1;
            end
        end
    end

    always @(posedge clk) begin
        if (w_layer_hs)
            begin
                // 安排扫描最小幅值 r_scan_min1_acc0 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_scan_min1_acc0 <= {ABS_W{1'b1}};
                // 安排扫描最小幅值 r_scan_min1_acc1 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_scan_min1_acc1 <= {ABS_W{1'b1}};
            end
        else if (w_scan_consume) begin
            // 仅在 r_scan_ret_last_pair 成立时进入下面分支，决定扫描末项标志的处理路径。
            if (r_scan_ret_last_pair)
                begin
                    // 安排扫描最小幅值 r_scan_min1_acc0 的非阻塞更新；右侧使用本次过程求值时的数据。
                    r_scan_min1_acc0 <= {ABS_W{1'b1}};
                    r_scan_min1_acc1 <= {ABS_W{1'b1}};
                end
            // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
            else begin
                // 安排扫描最小幅值 r_scan_min1_acc0 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_scan_min1_acc0 <= w_scan_min1_s0;
                r_scan_min1_acc1 <= w_scan_min1_s1;
            end
        end
    end

    always @(posedge clk) begin
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        if (w_layer_hs)
            begin
                // 安排扫描次小幅值 r_scan_min2_acc0 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_scan_min2_acc0 <= {ABS_W{1'b1}};
                r_scan_min2_acc1 <= {ABS_W{1'b1}};
            end
        // 仅在 w_scan_consume 成立时进入下面分支，决定扫描的处理路径。
        else if (w_scan_consume) begin
            if (r_scan_ret_last_pair)
                begin
                    // 安排扫描次小幅值 r_scan_min2_acc0 的非阻塞更新；右侧使用本次过程求值时的数据。
                    r_scan_min2_acc0 <= {ABS_W{1'b1}};
                    // 安排扫描次小幅值 r_scan_min2_acc1 的非阻塞更新；右侧使用本次过程求值时的数据。
                    r_scan_min2_acc1 <= {ABS_W{1'b1}};
                end
            else begin
                // 安排扫描次小幅值 r_scan_min2_acc0 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_scan_min2_acc0 <= w_scan_min2_s0;
                // 安排扫描次小幅值 r_scan_min2_acc1 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_scan_min2_acc1 <= w_scan_min2_s1;
            end
        end
    end

    always @(posedge clk) begin
        if (w_layer_hs)
            begin
                // 安排扫描索引最小幅值 r_scan_idx_min1_acc0 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_scan_idx_min1_acc0 <= {MIN_IDX_W{1'b0}};
                // 安排扫描索引最小幅值 r_scan_idx_min1_acc1 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_scan_idx_min1_acc1 <= {MIN_IDX_W{1'b0}};
            end
        else if (w_scan_consume) begin
            // 仅在 r_scan_ret_last_pair 成立时进入下面分支，决定扫描末项标志的处理路径。
            if (r_scan_ret_last_pair)
                begin
                    // 安排扫描索引最小幅值 r_scan_idx_min1_acc0 的非阻塞更新；右侧使用本次过程求值时的数据。
                    r_scan_idx_min1_acc0 <= {MIN_IDX_W{1'b0}};
                    r_scan_idx_min1_acc1 <= {MIN_IDX_W{1'b0}};
                end
            // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
            else begin
                // 安排扫描索引最小幅值 r_scan_idx_min1_acc0 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_scan_idx_min1_acc0 <= w_scan_idx_min1_s0;
                r_scan_idx_min1_acc1 <= w_scan_idx_min1_s1;
            end
        end
    end

    // ====================================================
    // 行扫描 / 行写回计数
    // ====================================================
    always @(posedge clk or negedge rst_n) begin
        // 检查对象或本分支的前提，条件为 !rst_n；不满足后续要求时不继续使用对应数据。
        if (!rst_n)
            r_rows_scanned_done <= {ZCNT_W{1'b0}};
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            // 安排完成 r_rows_scanned_done 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_rows_scanned_done <= {ZCNT_W{1'b0}};
        else if (w_scan_consume && r_scan_ret_last_pair)
            // 安排完成 r_rows_scanned_done 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_rows_scanned_done <= r_rows_scanned_done + 2'd2;
    end

    always @(posedge clk or negedge rst_n) begin
        // 检查对象或本分支的前提，条件为 !rst_n；不满足后续要求时不继续使用对应数据。
        if (!rst_n)
            r_rows_wb_done <= {ZCNT_W{1'b0}};
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            // 安排写回完成 r_rows_wb_done 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_rows_wb_done <= {ZCNT_W{1'b0}};
        else if (w_wb_do && w_wb_last_pair)
            // 安排写回完成 r_rows_wb_done 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_rows_wb_done <= r_rows_wb_done + 2'd2;
    end

    // ====================================================
    // WB 当前行控制
    // ====================================================
    always @(posedge clk or negedge rst_n) begin
        // 检查对象或本分支的前提，条件为 !rst_n；不满足后续要求时不继续使用对应数据。
        if (!rst_n)
            r_wb_edge <= {ROWW_W{1'b0}};
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            // 安排写回边 r_wb_edge 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_wb_edge <= {ROWW_W{1'b0}};
        else if (w_wb_do) begin
            // 仅在 w_wb_last_pair 成立时进入下面分支，决定写回末项标志的处理路径。
            if (w_wb_last_pair)
                r_wb_edge <= {ROWW_W{1'b0}};
            // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
            else
                // 安排写回边 r_wb_edge 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_wb_edge <= w_wb_edge_cur + 1'b1;
        end
    end

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 把写回活动 r_wb_active 置为初始零值或空值，避免沿用未准备的状态。
            r_wb_active <= 1'b0;
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            r_wb_active <= 1'b0;
        // 仅在 w_wb_do 成立时进入下面分支，决定写回的处理路径。
        else if (w_wb_do) begin
            // 仅在 w_wb_last_pair 成立时进入下面分支，决定写回末项标志的处理路径。
            if (w_wb_last_pair)
                r_wb_active <= 1'b0;
            // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
            else
                // 安排写回活动 r_wb_active 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_wb_active <= 1'b1;
        end
    end

    // WB BRAM 同步读返回后的计算级有效信号
    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 把写回有效标志 r_wb_calc_valid 置为初始零值或空值，避免沿用未准备的状态。
            r_wb_calc_valid <= 1'b0;
        // 仅在 w_layer_hs 成立时进入下面分支，决定层的处理路径。
        else if (w_layer_hs)
            r_wb_calc_valid <= 1'b0;
        // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
        else
            r_wb_calc_valid <= w_wb_do;
    end

    // WB issue 级元信息打一拍，与 V2C BRAM dout 对齐
    always @(posedge clk) begin
        // 仅在 w_wb_do 成立时进入下面分支，决定写回的处理路径。
        if (w_wb_do) begin
            // 安排写回末项标志 r_wb_calc_last_pair 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_wb_calc_last_pair  <= w_wb_last_pair;
            r_wb_calc_start_pair <= w_wb_start_now;

            // 安排写回校验行 r_wb_calc_row_cur 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_wb_calc_row_cur    <= w_wb_row_cur;
            // 安排写回 r_wb_calc_row1_cur 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_wb_calc_row1_cur   <= w_wb_row1_cur;
            r_wb_calc_edge       <= w_wb_edge_cur;

            // 安排写回 r_wb_calc_addr0_full 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_wb_calc_addr0_full <= w_wb_addr0_full;
            // 安排写回 r_wb_calc_addr1_full 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_wb_calc_addr1_full <= w_wb_addr1_full;

            r_wb_calc_sign_parity0 <= r_row_sign_parity_b0;
            // 安排写回符号 r_wb_calc_sign_parity1 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_wb_calc_sign_parity1 <= r_row_sign_parity_b1;
            // 安排写回最小幅值 r_wb_calc_min1_n0 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_wb_calc_min1_n0      <= r_row_min1_n_b0;
            r_wb_calc_min1_n1      <= r_row_min1_n_b1;
            // 安排写回次小幅值 r_wb_calc_min2_n0 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_wb_calc_min2_n0      <= r_row_min2_n_b0;
            r_wb_calc_min2_n1      <= r_row_min2_n_b1;
            // 安排写回索引最小幅值 r_wb_calc_idx_min1_0 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_wb_calc_idx_min1_0   <= r_row_idx_min1_b0;
            // 安排写回索引最小幅值 r_wb_calc_idx_min1_1 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_wb_calc_idx_min1_1   <= r_row_idx_min1_b1;
        end
    end

    always @(posedge clk) begin
        if (r_wb_calc_valid) begin
            // 安排写回符号掩码 r_wb_sign_mask_acc0 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_wb_sign_mask_acc0 <= w_wb_sign_mask_n0;
            // 安排写回符号掩码 r_wb_sign_mask_acc1 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_wb_sign_mask_acc1 <= w_wb_sign_mask_n1;
        end
    end

    // ====================================================
    // OUTPUT 控制
    // ====================================================
    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 安排输出列块 r_out_issue_col 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_out_issue_col <= {APP_RAM_AW{1'b0}};
        // 仅在 i_output_start 成立时进入下面分支，决定输出启动的处理路径。
        else if (i_output_start)
            r_out_issue_col <= {APP_RAM_AW{1'b0}};
        // 仅在 w_out_issue_fire 成立时进入下面分支，决定输出的处理路径。
        else if (w_out_issue_fire) begin
            // 仅在 w_out_issue_last_scalar 成立时进入下面分支，决定输出末项标志的处理路径。
            if (w_out_issue_last_scalar)
                r_out_issue_col <= {APP_RAM_AW{1'b0}};
            // 仅在 r_out_issue_z == w_blk_mask 成立时进入下面分支，决定输出、块掩码的处理路径。
            else if (r_out_issue_z == w_blk_mask)
                // 安排输出列块 r_out_issue_col 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_out_issue_col <= r_out_issue_col + 1'b1;
        end
    end

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 安排输出 r_out_issue_z 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_out_issue_z <= {SHIFT_W{1'b0}};
        else if (i_output_start)
            // 安排输出 r_out_issue_z 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_out_issue_z <= {SHIFT_W{1'b0}};
        // 仅在 w_out_issue_fire 成立时进入下面分支，决定输出的处理路径。
        else if (w_out_issue_fire) begin
            if (w_out_issue_last_scalar)
                // 安排输出 r_out_issue_z 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_out_issue_z <= {SHIFT_W{1'b0}};
            // 仅在 r_out_issue_z == w_blk_mask 成立时进入下面分支，决定输出、块掩码的处理路径。
            else if (r_out_issue_z == w_blk_mask)
                r_out_issue_z <= {SHIFT_W{1'b0}};
            // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
            else
                // 安排输出 r_out_issue_z 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_out_issue_z <= r_out_issue_z + 1'b1;
        end
    end

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 把输出完成 r_out_issue_done 置为初始零值或空值，避免沿用未准备的状态。
            r_out_issue_done <= 1'b0;
        // 仅在 i_output_start 成立时进入下面分支，决定输出启动的处理路径。
        else if (i_output_start)
            r_out_issue_done <= 1'b0;
        // 仅在 w_out_issue_fire && w_out_issue_last_scalar 成立时进入下面分支，决定输出、输出末项标志的处理路径。
        else if (w_out_issue_fire && w_out_issue_last_scalar)
            // 安排输出完成 r_out_issue_done 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_out_issue_done <= 1'b1;
    end

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 把输出待合并部分和 r_out_pending 置为初始零值或空值，避免沿用未准备的状态。
            r_out_pending <= 1'b0;
        else if (i_output_start)
            // 把输出待合并部分和 r_out_pending 置为初始零值或空值，避免沿用未准备的状态。
            r_out_pending <= 1'b0;
        // 仅在 w_out_issue_fire 成立时进入下面分支，决定输出的处理路径。
        else if (w_out_issue_fire)
            r_out_pending <= 1'b1;
        // 仅在 w_out_transfer 成立时进入下面分支，决定输出的处理路径。
        else if (w_out_transfer)
            // 把输出待合并部分和 r_out_pending 置为初始零值或空值，避免沿用未准备的状态。
            r_out_pending <= 1'b0;
    end

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 把输出待合并部分和末项标志 r_out_pending_last_scalar 置为初始零值或空值，避免沿用未准备的状态。
            r_out_pending_last_scalar <= 1'b0;
        // 仅在 i_output_start 成立时进入下面分支，决定输出启动的处理路径。
        else if (i_output_start)
            r_out_pending_last_scalar <= 1'b0;
        // 仅在 w_out_issue_fire 成立时进入下面分支，决定输出的处理路径。
        else if (w_out_issue_fire)
            // 安排输出待合并部分和末项标志 r_out_pending_last_scalar 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_out_pending_last_scalar <= w_out_issue_last_scalar;
    end

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            // 把输出有效标志 r_out_valid 置为初始零值或空值，避免沿用未准备的状态。
            r_out_valid <= 1'b0;
        // 仅在 i_output_start 成立时进入下面分支，决定输出启动的处理路径。
        else if (i_output_start)
            r_out_valid <= 1'b0;
        // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
        else begin
            if (w_out_transfer)
                // 安排输出有效标志 r_out_valid 的非阻塞更新；右侧使用本次过程求值时的数据。
                r_out_valid <= 1'b1;
            // 仅在 w_out_accept 成立时进入下面分支，决定输出接受的处理路径。
            else if (w_out_accept)
                r_out_valid <= 1'b0;
        end
    end

    always @(posedge clk) begin
        // 仅在 w_out_transfer 成立时进入下面分支，决定输出的处理路径。
        if (w_out_transfer)
            // 安排输出末项标志 r_out_last 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_out_last <= r_out_pending_last_scalar;
        else if (w_out_accept)
            // 把输出末项标志 r_out_last 置为初始零值或空值，避免沿用未准备的状态。
            r_out_last <= 1'b0;
    end

    always @(posedge clk) begin
        // 仅在 w_out_transfer 成立时进入下面分支，决定输出的处理路径。
        if (w_out_transfer)
            r_out_code_data_app <= w_app_scalar_rd_out;
    end

    // ====================================================
    // bank0/bank1 最终统计量
    // ====================================================
    always @(posedge clk) begin
        // 仅在 w_scan_consume && r_scan_ret_last_pair 成立时进入下面分支，决定扫描、扫描末项标志的处理路径。
        if (w_scan_consume && r_scan_ret_last_pair)
            // 安排校验行符号奇偶 r_row_sign_parity_b0 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_row_sign_parity_b0 <= w_scan_sign_parity_s0;
    end

    always @(posedge clk) begin
        if (w_scan_consume && r_scan_ret_last_pair)
            // 安排校验行最小幅值项数 r_row_min1_n_b0 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_row_min1_n_b0 <= w_scan_min1_norm0;
    end

    always @(posedge clk) begin
        if (w_scan_consume && r_scan_ret_last_pair)
            // 安排校验行次小幅值项数 r_row_min2_n_b0 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_row_min2_n_b0 <= w_scan_min2_norm0;
    end

    always @(posedge clk) begin
        // 仅在 w_scan_consume && r_scan_ret_last_pair 成立时进入下面分支，决定扫描、扫描末项标志的处理路径。
        if (w_scan_consume && r_scan_ret_last_pair)
            r_row_idx_min1_b0 <= w_scan_idx_min1_s0;
    end

    always @(posedge clk) begin
        // 仅在 w_scan_consume && r_scan_ret_last_pair 成立时进入下面分支，决定扫描、扫描末项标志的处理路径。
        if (w_scan_consume && r_scan_ret_last_pair)
            // 安排校验行符号奇偶 r_row_sign_parity_b1 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_row_sign_parity_b1 <= w_scan_sign_parity_s1;
    end

    always @(posedge clk) begin
        if (w_scan_consume && r_scan_ret_last_pair)
            // 安排校验行最小幅值项数 r_row_min1_n_b1 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_row_min1_n_b1 <= w_scan_min1_norm1;
    end

    always @(posedge clk) begin
        // 仅在 w_scan_consume && r_scan_ret_last_pair 成立时进入下面分支，决定扫描、扫描末项标志的处理路径。
        if (w_scan_consume && r_scan_ret_last_pair)
            r_row_min2_n_b1 <= w_scan_min2_norm1;
    end

    always @(posedge clk) begin
        // 仅在 w_scan_consume && r_scan_ret_last_pair 成立时进入下面分支，决定扫描、扫描末项标志的处理路径。
        if (w_scan_consume && r_scan_ret_last_pair)
            // 安排校验行索引最小幅值 r_row_idx_min1_b1 的非阻塞更新；右侧使用本次过程求值时的数据。
            r_row_idx_min1_b1 <= w_scan_idx_min1_s1;
    end

    // synthesis translate_off

    // 检查 V2C BRAM 是否出现同 bank 同周期读写端口冲突。
    // 如果触发，说明 WB 落后 SCAN 超过 1 行，需要增加 stall 或复制更多 V2C RAM。
    always @(posedge clk) begin
        if (w_scan_consume && w_wb_do &&
            (r_scan_ret_row_z[1] == w_wb_row_cur[1])) begin
            $display("ERROR: V2C ping-pong slot collision at %0t", $time);
            $finish;
        end
    end
    // synthesis translate_on

    // ====================================================
    // 工具函数
    // ====================================================

    /*
     * 根据当前Z生成块内地址掩码。
     * 支持的Z为2次幂，因此低位掩码可实现对应取模。
     */
    function [SHIFT_W-1:0] f_blk_mask;
        // 输入接口 blk_size：用于块容量；位段[SHIFT_W:0]表示相应值。
        input [SHIFT_W:0] blk_size;
        begin
            // 按当前状态或模式选择唯一处理分支；默认分支处理未列出的取值。
            case (blk_size)
                // 更新块掩码 f_blk_mask，供下面依赖该量的计算或存储访问使用。
                8:       f_blk_mask = {{(SHIFT_W-3){1'b0}}, 3'b111};
                // 更新块掩码 f_blk_mask，供下面依赖该量的计算或存储访问使用。
                16:      f_blk_mask = {{(SHIFT_W-4){1'b0}}, 4'b1111};
                // 更新块掩码 f_blk_mask，供下面依赖该量的计算或存储访问使用。
                32:      f_blk_mask = {{(SHIFT_W-5){1'b0}}, 5'b1_1111};
                // 更新块掩码 f_blk_mask，供下面依赖该量的计算或存储访问使用。
                64:      f_blk_mask = {{(SHIFT_W-6){1'b0}}, 6'b11_1111};
                128:     f_blk_mask = {SHIFT_W{1'b1}};
                // 更新块掩码 f_blk_mask，供下面依赖该量的计算或存储访问使用。
                default: f_blk_mask = {SHIFT_W{1'b1}};
            endcase
        end
    endfunction

    /*
     * 对块内地址加循环移位并回绕。
     * 返回地址仍落在当前Z范围内。
     */
    function [SHIFT_W-1:0] f_rot_z;
        // 输入接口 row_z：用于校验行；位段[SHIFT_W-1:0]表示相应值。
        input [SHIFT_W-1:0] row_z;
        // 输入接口 shift：用于循环移位；位段[SHIFT_W-1:0]表示相应值。
        input [SHIFT_W-1:0] shift;
        // 输入接口 mask：用于掩码；位段[SHIFT_W-1:0]表示相应值。
        input [SHIFT_W-1:0] mask;
        // 过程变量 sum_z：用于和；位段[SHIFT_W-1:0]表示相应值。
        reg   [SHIFT_W-1:0] sum_z;
        begin
            sum_z   = row_z + shift;
            // 更新局部量 f_rot_z，供下面依赖该量的计算或存储访问使用。
            f_rot_z = sum_z & mask;
        end
    endfunction

    /*
     * 把逻辑变量或校验位置转换为实际存储地址。
     * 地址最低位与存储体选择配套，不能独立修改某一个映射函数。
     */
    function [APP_SCALAR_AW-1:0] f_app_addr_dyn;
        // 输入接口 base_col：用于列块；位段[APP_RAM_AW-1:0]表示相应值。
        input [APP_RAM_AW-1:0] base_col;
        // 输入接口 z：用于局部量；位段[SHIFT_W-1:0]表示相应值。
        input [SHIFT_W-1:0]    z;
        begin
            // 更新后验软值地址 f_app_addr_dyn，供下面依赖该量的计算或存储访问使用。
            f_app_addr_dyn = {base_col, z};
        end
    endfunction

    /*
     * 把逻辑变量或校验位置转换为实际存储地址。
     * 地址最低位与存储体选择配套，不能独立修改某一个映射函数。
     */
    function [APP_BANK_ID_W-1:0] f_app_bank_id;
        // 输入接口 full_addr：用于地址；位段[APP_SCALAR_AW-1:0]表示相应值。
        input [APP_SCALAR_AW-1:0] full_addr;
        begin
            // 更新后验软值存储体 f_app_bank_id，供下面依赖该量的计算或存储访问使用。
            f_app_bank_id = full_addr[0];
        end
    endfunction

    /*
     * 把逻辑变量或校验位置转换为实际存储地址。
     * 地址最低位与存储体选择配套，不能独立修改某一个映射函数。
     */
    function [APP_BANK_AW-1:0] f_app_bank_addr;
        // 输入接口 full_addr：用于地址；位段[APP_SCALAR_AW-1:0]表示相应值。
        input [APP_SCALAR_AW-1:0] full_addr;
        begin
            // 从打包总线提取相应位段形成后验软值存储体地址 f_app_bank_addr，位段位置必须与接口打包定义一致。
            f_app_bank_addr = full_addr[APP_SCALAR_AW-1:1];
        end
    endfunction

    /*
     * 把逻辑变量或校验位置转换为实际存储地址。
     * 地址最低位与存储体选择配套，不能独立修改某一个映射函数。
     */
    function [C2V_STAT_AW-1:0] f_c2v_bank_addr_dyn;
        // 输入接口 base_row：用于校验行；位段[BASE_ROW_AWIDTH-1:0]表示相应值。
        input [BASE_ROW_AWIDTH-1:0] base_row;
        // 输入接口 row_z：用于校验行；位段[SHIFT_W-1:0]表示相应值。
        input [SHIFT_W-1:0]         row_z;
        begin
            // 从打包总线提取相应位段形成校验到变量消息存储体地址 f_c2v_bank_addr_dyn，位段位置必须与接口打包定义一致。
            f_c2v_bank_addr_dyn = {base_row, row_z[SHIFT_W-1:1]};
        end
    endfunction


    // Input values >= 2**C2V_W already saturate after either alpha.
    // This removes unused high product bits while preserving exact rounding.
    /*
     * 按当前迭代系数对非负幅值归一化。
     * 前20轮乘7后除8并向下取整，第21轮起按单位系数处理。
     * 中间计算先扩宽，再按C2V幅值范围限幅。
     */
    function [C2V_W-2:0] f_norm_mag_nms_adapt;
        // 输入接口 mag_in：用于幅值输入；位段[ABS_W-1:0]表示相应值。
        input [ABS_W-1:0] mag_in;
        input [5:0] iter_cnt;
        // 过程变量 wide：用于局部量；位段[C2V_W+2:0]表示相应值。
        reg [C2V_W+2:0] wide;
        // 过程变量 mul7：用于局部量；位段[C2V_W+2:0]表示相应值。
        reg [C2V_W+2:0] mul7;
        begin
            // 从打包总线提取相应位段形成局部量 wide，位段位置必须与接口打包定义一致。
            wide = {3'b000,mag_in[C2V_W-1:0]};
            // 更新局部量 mul7，供下面依赖该量的计算或存储访问使用。
            mul7 = (wide << 3) - wide;
            // 仅在 iter_cnt < 20 成立时进入下面分支，决定迭代计数的处理路径。
            if(iter_cnt < 20) begin
                // 仅在 (|(mag_in >> C2V_W)) || mul7[C2V_W+2] 成立时进入下面分支，决定幅值输入、校验到变量消息位宽的处理路径。
                if ((|(mag_in >> C2V_W)) || mul7[C2V_W+2])
                    // 更新归一化基准幅值 f_norm_mag_nms_adapt，供下面依赖该量的计算或存储访问使用。
                    f_norm_mag_nms_adapt = {(C2V_W-1){1'b1}};
                // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
                else f_norm_mag_nms_adapt = mul7[C2V_W+1:3];
            end else begin
                if (|mag_in[ABS_W-1:C2V_W-1]) f_norm_mag_nms_adapt = {(C2V_W-1){1'b1}};
                // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
                else f_norm_mag_nms_adapt = mag_in[C2V_W-2:0];
            end
        end
    endfunction

    /*
     * 由保存的两个最小值、位置及符号恢复旧C2V。
     * 第一轮有效性由调用方控制，不能把上帧行状态当作本帧消息。
     */
    function signed [C2V_W-1:0] f_rebuild_old_c2v;
        // 输入接口 min1_n：用于最小幅值项数；位段[C2V_W-2:0]表示相应值。
        input [C2V_W-2:0]          min1_n;
        // 输入接口 min2_n：用于次小幅值项数；位段[C2V_W-2:0]表示相应值。
        input [C2V_W-2:0]          min2_n;
        // 输入接口 idx_min1：用于索引最小幅值；位段[MIN_IDX_W-1:0]表示相应值。
        input [MIN_IDX_W-1:0]         idx_min1;
        // 输入接口 sign_mask：用于符号掩码；位段[MAX_ROW_WEIGHT-1:0]表示相应值。
        input [MAX_ROW_WEIGHT-1:0] sign_mask;
        // 输入接口 edge_idx：用于边索引；位段[ROWW_W-1:0]表示相应值。
        input [ROWW_W-1:0]         edge_idx;
        // 过程变量 use_mag：用于幅值；位段[C2V_W-2:0]表示相应值。
        reg [C2V_W-2:0] use_mag;
        reg [C2V_W-1:0] tmp;
        begin
            // 仅在 edge_idx == idx_min1 成立时进入下面分支，决定边索引、索引最小幅值的处理路径。
            if (edge_idx == idx_min1)
                // 更新幅值 use_mag，供下面依赖该量的计算或存储访问使用。
                use_mag = min2_n;
            // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
            else
                // 更新幅值 use_mag，供下面依赖该量的计算或存储访问使用。
                use_mag = min1_n;

            // 更新局部量 tmp，供下面依赖该量的计算或存储访问使用。
            tmp = {1'b0, use_mag};

            // 仅在 sign_mask[edge_idx] 成立时进入下面分支，决定符号掩码、边索引的处理路径。
            if (sign_mask[edge_idx])
                // 更新旧值校验到变量消息 f_rebuild_old_c2v，供下面依赖该量的计算或存储访问使用。
                f_rebuild_old_c2v = ~tmp + 1'b1;
            else
                // 更新旧值校验到变量消息 f_rebuild_old_c2v，供下面依赖该量的计算或存储访问使用。
                f_rebuild_old_c2v = tmp;
        end
    endfunction

    /*
     * 对C2V执行符号扩展以参加较宽的加减运算。
     * 高位复制符号位，不能使用无符号补零。
     */
    function signed [V2C_W-1:0] f_sext_c2v_to_v2c;
        // 输入接口 din：用于局部量；位段[C2V_W-1:0]表示相应值。
        input signed [C2V_W-1:0] din;
        begin
            // 更新校验到变量消息变量到校验消息 f_sext_c2v_to_v2c，供下面依赖该量的计算或存储访问使用。
            f_sext_c2v_to_v2c = {{(V2C_W-C2V_W){din[C2V_W-1]}}, din};
        end
    endfunction

    /*
     * 对C2V执行符号扩展以参加较宽的加减运算。
     * 高位复制符号位，不能使用无符号补零。
     */
    function signed [APP_W-1:0] f_sext_c2v_to_app;
        // 输入接口 din：用于局部量；位段[C2V_W-1:0]表示相应值。
        input signed [C2V_W-1:0] din;
        begin
            // 更新校验到变量消息后验软值 f_sext_c2v_to_app，供下面依赖该量的计算或存储访问使用。
            f_sext_c2v_to_app = {{(APP_W-C2V_W){din[C2V_W-1]}}, din};
        end
    endfunction


    /*
     * 把宽中间结果限制到指定逻辑位宽。
     * 正负端点按对称规则定义，比较必须保持有符号含义。
     */
    function signed [V2C_W-1:0] f_sat_signed_v2c;
        // 输入接口 din：用于局部量；位段[V2C_W:0]表示相应值。
        input signed [V2C_W:0] din;
        begin
            // 仅在 din[V2C_W] != din[V2C_W-1] 成立时进入下面分支，决定变量到校验消息位宽的处理路径。
            if (din[V2C_W] != din[V2C_W-1]) begin
                // 仅在 din[V2C_W] 成立时进入下面分支，决定变量到校验消息位宽的处理路径。
                if (din[V2C_W])
                    // 更新变量到校验消息 f_sat_signed_v2c，供下面依赖该量的计算或存储访问使用。
                    f_sat_signed_v2c = {1'b1, {(V2C_W-2){1'b0}}, 1'b1}; // symmetric minimum
                // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
                else
                    // 更新变量到校验消息 f_sat_signed_v2c，供下面依赖该量的计算或存储访问使用。
                    f_sat_signed_v2c = {1'b0, {(V2C_W-1){1'b1}}}; // max
            end
            // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
            else begin
                // 为变量到校验消息 f_sat_signed_v2c 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
                f_sat_signed_v2c = (din[V2C_W-1:0] == {1'b1, {(V2C_W-1){1'b0}}}) ? {1'b1, {(V2C_W-2){1'b0}}, 1'b1} : din[V2C_W-1:0];
            end
        end
    endfunction


    /*
     * 把宽中间结果限制到指定逻辑位宽。
     * 正负端点按对称规则定义，比较必须保持有符号含义。
     */
    function signed [APP_W-1:0] f_sat_signed_app;
    // 输入接口 din：用于局部量；位段[APP_W:0]表示相应值。
    input signed [APP_W:0] din;
    begin
        // 仅在 din[APP_W] != din[APP_W-1] 成立时进入下面分支，决定后验软值位宽的处理路径。
        if (din[APP_W] != din[APP_W-1]) begin
            if (din[APP_W])
                // 更新后验软值 f_sat_signed_app，供下面依赖该量的计算或存储访问使用。
                f_sat_signed_app = {1'b1, {(APP_W-2){1'b0}}, 1'b1}; // symmetric minimum
            // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
            else
                // 更新后验软值 f_sat_signed_app，供下面依赖该量的计算或存储访问使用。
                f_sat_signed_app = {1'b0, {(APP_W-1){1'b1}}}; // max
        end
        // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
        else begin
            // 为后验软值 f_sat_signed_app 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
            f_sat_signed_app = (din[APP_W-1:0] == {1'b1, {(APP_W-1){1'b0}}}) ? {1'b1, {(APP_W-2){1'b0}}, 1'b1} : din[APP_W-1:0];
        end
    end
endfunction

endmodule
