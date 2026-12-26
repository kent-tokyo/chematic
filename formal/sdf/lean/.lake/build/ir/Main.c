// Lean compiler output
// Module: Main
// Imports: public import Init public import Sdf
#include <lean/lean.h>
#if defined(__clang__)
#pragma clang diagnostic ignored "-Wunused-parameter"
#pragma clang diagnostic ignored "-Wunused-label"
#elif defined(__GNUC__) && !defined(__CLANG__)
#pragma GCC diagnostic ignored "-Wunused-parameter"
#pragma GCC diagnostic ignored "-Wunused-label"
#pragma GCC diagnostic ignored "-Wunused-but-set-variable"
#endif
#ifdef __cplusplus
extern "C" {
#endif
static const lean_string_object lp_sdf_split___closed__0_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 1, .m_capacity = 1, .m_length = 0, .m_data = ""};
static const lean_object* lp_sdf_split___closed__0 = (const lean_object*)&lp_sdf_split___closed__0_value;
lean_object* lean_string_utf8_byte_size(lean_object*);
uint8_t lean_nat_dec_eq(lean_object*, lean_object*);
uint8_t lean_string_dec_eq(lean_object*, lean_object*);
lean_object* l_String_splitOnAux(lean_object*, lean_object*, lean_object*, lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_split(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_split___boxed(lean_object*, lean_object*);
lean_object* l_String_Slice_Pos_nextn(lean_object*, lean_object*, lean_object*);
lean_object* l_String_Slice_toString(lean_object*);
lean_object* l_String_Slice_toNat_x21(lean_object*);
lean_object* l_String_Slice_Pos_get_x3f(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_parseLine(lean_object*);
lean_object* l_List_reverse___redArg(lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00size_spec__0(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_foldr___at___00List_sum___at___00size_spec__1_spec__1(lean_object*, lean_object*);
lean_object* lean_nat_add(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_foldr___at___00List_sum___at___00size_spec__1_spec__1___boxed(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_sum___at___00size_spec__1(lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_sum___at___00size_spec__1___boxed(lean_object*);
LEAN_EXPORT lean_object* lp_sdf_size(lean_object*);
uint8_t lean_uint32_dec_eq(uint32_t, uint32_t);
LEAN_EXPORT uint8_t lp_sdf_model___lam__0(lean_object*);
LEAN_EXPORT lean_object* lp_sdf_model___lam__0___boxed(lean_object*);
LEAN_EXPORT uint8_t lp_sdf_model___lam__1(lean_object*);
LEAN_EXPORT lean_object* lp_sdf_model___lam__1___boxed(lean_object*);
static const lean_closure_object lp_sdf_model___closed__0_value = {.m_header = {.m_rc = 0, .m_cs_sz = sizeof(lean_closure_object) + sizeof(void*)*0, .m_other = 0, .m_tag = 245}, .m_fun = (void*)lp_sdf_model___lam__0___boxed, .m_arity = 1, .m_num_fixed = 0, .m_objs = {} };
static const lean_object* lp_sdf_model___closed__0 = (const lean_object*)&lp_sdf_model___closed__0_value;
static const lean_closure_object lp_sdf_model___closed__1_value = {.m_header = {.m_rc = 0, .m_cs_sz = sizeof(lean_closure_object) + sizeof(void*)*0, .m_other = 0, .m_tag = 245}, .m_fun = (void*)lp_sdf_model___lam__1___boxed, .m_arity = 1, .m_num_fixed = 0, .m_objs = {} };
static const lean_object* lp_sdf_model___closed__1 = (const lean_object*)&lp_sdf_model___closed__1_value;
lean_object* lp_sdf_Sdf_records___redArg(lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_model(lean_object*);
static const lean_string_object lp_sdf_report___closed__0_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 2, .m_capacity = 2, .m_length = 1, .m_data = ":"};
static const lean_object* lp_sdf_report___closed__0 = (const lean_object*)&lp_sdf_report___closed__0_value;
lean_object* l_Nat_reprFast(lean_object*);
lean_object* lean_string_append(lean_object*, lean_object*);
lean_object* l_List_lengthTR___redArg(lean_object*);
LEAN_EXPORT lean_object* lp_sdf_report(lean_object*, lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_report___boxed(lean_object*, lean_object*, lean_object*, lean_object*);
lean_object* lp_sdf_Sdf_body___redArg(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_modelReader(lean_object*, lean_object*);
uint8_t l_List_all___redArg(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00readerReport_spec__0(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00readerReport_spec__1(lean_object*, lean_object*);
static const lean_string_object lp_sdf_readerReport___closed__0_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 2, .m_capacity = 2, .m_length = 1, .m_data = ","};
static const lean_object* lp_sdf_readerReport___closed__0 = (const lean_object*)&lp_sdf_readerReport___closed__0_value;
static const lean_string_object lp_sdf_readerReport___closed__1_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 2, .m_capacity = 2, .m_length = 1, .m_data = "/"};
static const lean_object* lp_sdf_readerReport___closed__1 = (const lean_object*)&lp_sdf_readerReport___closed__1_value;
lean_object* lp_sdf_Sdf_blocks___redArg(lean_object*, lean_object*);
lean_object* l_String_intercalate(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_readerReport(lean_object*);
lean_object* l_List_drop___redArg(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00verdict_spec__4(lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00verdict_spec__4___boxed(lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00verdict_spec__0(lean_object*, lean_object*);
lean_object* lean_array_to_list(lean_object*);
lean_object* l_List_foldl___at___00Array_appendList_spec__0___redArg(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf___private_Init_Data_List_Impl_0__List_flatMapTR_go___at___00verdict_spec__1(lean_object*, lean_object*);
lean_object* lean_mk_empty_array_with_capacity(lean_object*);
static lean_once_cell_t lp_sdf_List_mapTR_loop___at___00verdict_spec__5___closed__0_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_sdf_List_mapTR_loop___at___00verdict_spec__5___closed__0;
lean_object* l___private_Init_Data_List_Impl_0__List_takeTR_go___redArg(lean_object*, lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00verdict_spec__5(lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00verdict_spec__3(lean_object*, lean_object*);
static const lean_string_object lp_sdf_List_foldl___at___00List_toString___at___00verdict_spec__2_spec__2___closed__0_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 3, .m_capacity = 3, .m_length = 2, .m_data = ", "};
static const lean_object* lp_sdf_List_foldl___at___00List_toString___at___00verdict_spec__2_spec__2___closed__0 = (const lean_object*)&lp_sdf_List_foldl___at___00List_toString___at___00verdict_spec__2_spec__2___closed__0_value;
lean_object* lean_string_append(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_foldl___at___00List_toString___at___00verdict_spec__2_spec__2(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_foldl___at___00List_toString___at___00verdict_spec__2_spec__2___boxed(lean_object*, lean_object*);
static const lean_string_object lp_sdf_List_toString___at___00verdict_spec__2___closed__0_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 3, .m_capacity = 3, .m_length = 2, .m_data = "[]"};
static const lean_object* lp_sdf_List_toString___at___00verdict_spec__2___closed__0 = (const lean_object*)&lp_sdf_List_toString___at___00verdict_spec__2___closed__0_value;
static const lean_string_object lp_sdf_List_toString___at___00verdict_spec__2___closed__1_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 2, .m_capacity = 2, .m_length = 1, .m_data = "["};
static const lean_object* lp_sdf_List_toString___at___00verdict_spec__2___closed__1 = (const lean_object*)&lp_sdf_List_toString___at___00verdict_spec__2___closed__1_value;
static const lean_string_object lp_sdf_List_toString___at___00verdict_spec__2___closed__2_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 2, .m_capacity = 2, .m_length = 1, .m_data = "]"};
static const lean_object* lp_sdf_List_toString___at___00verdict_spec__2___closed__2 = (const lean_object*)&lp_sdf_List_toString___at___00verdict_spec__2___closed__2_value;
lean_object* lean_string_push(lean_object*, uint32_t);
LEAN_EXPORT lean_object* lp_sdf_List_toString___at___00verdict_spec__2(lean_object*);
LEAN_EXPORT lean_object* lp_sdf_List_toString___at___00verdict_spec__2___boxed(lean_object*);
static const lean_string_object lp_sdf_verdict___closed__0_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 2, .m_capacity = 2, .m_length = 1, .m_data = "|"};
static const lean_object* lp_sdf_verdict___closed__0 = (const lean_object*)&lp_sdf_verdict___closed__0_value;
static const lean_string_object lp_sdf_verdict___closed__1_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 26, .m_capacity = 26, .m_length = 25, .m_data = "reader-mismatch expected "};
static const lean_object* lp_sdf_verdict___closed__1 = (const lean_object*)&lp_sdf_verdict___closed__1_value;
static const lean_string_object lp_sdf_verdict___closed__2_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 27, .m_capacity = 27, .m_length = 26, .m_data = "records-mismatch expected "};
static const lean_object* lp_sdf_verdict___closed__2 = (const lean_object*)&lp_sdf_verdict___closed__2_value;
static const lean_string_object lp_sdf_verdict___closed__3_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 26, .m_capacity = 26, .m_length = 25, .m_data = "resume-mismatch expected "};
static const lean_object* lp_sdf_verdict___closed__3 = (const lean_object*)&lp_sdf_verdict___closed__3_value;
static const lean_string_object lp_sdf_verdict___closed__4_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 3, .m_capacity = 3, .m_length = 2, .m_data = "ok"};
static const lean_object* lp_sdf_verdict___closed__4 = (const lean_object*)&lp_sdf_verdict___closed__4_value;
static const lean_string_object lp_sdf_verdict___closed__5_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 30, .m_capacity = 30, .m_length = 29, .m_data = "checkpoint-mismatch expected "};
static const lean_object* lp_sdf_verdict___closed__5 = (const lean_object*)&lp_sdf_verdict___closed__5_value;
static const lean_string_object lp_sdf_verdict___closed__6_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 2, .m_capacity = 2, .m_length = 1, .m_data = ";"};
static const lean_object* lp_sdf_verdict___closed__6 = (const lean_object*)&lp_sdf_verdict___closed__6_value;
static const lean_string_object lp_sdf_verdict___closed__7_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 9, .m_capacity = 9, .m_length = 8, .m_data = "bad-line"};
static const lean_object* lp_sdf_verdict___closed__7 = (const lean_object*)&lp_sdf_verdict___closed__7_value;
uint8_t l_List_beq___at___00Lean_Syntax_instBEqPreresolved_beq_spec__0(lean_object*, lean_object*);
lean_object* l_List_range(lean_object*);
LEAN_EXPORT lean_object* lp_sdf_verdict(lean_object*);
LEAN_EXPORT lean_object* lp_sdf_verdict___boxed(lean_object*);
lean_object* lean_get_stdout();
LEAN_EXPORT lean_object* lp_sdf_IO_print___at___00IO_println___at___00loop_spec__0_spec__0(lean_object*);
LEAN_EXPORT lean_object* lp_sdf_IO_print___at___00IO_println___at___00loop_spec__0_spec__0___boxed(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_IO_println___at___00loop_spec__0(lean_object*);
LEAN_EXPORT lean_object* lp_sdf_IO_println___at___00loop_spec__0___boxed(lean_object*, lean_object*);
static const lean_string_object lp_sdf_loop___closed__0_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 2, .m_capacity = 2, .m_length = 1, .m_data = " "};
static const lean_object* lp_sdf_loop___closed__0 = (const lean_object*)&lp_sdf_loop___closed__0_value;
static const lean_string_object lp_sdf_loop___closed__1_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 7, .m_capacity = 7, .m_length = 6, .m_data = " case "};
static const lean_object* lp_sdf_loop___closed__1 = (const lean_object*)&lp_sdf_loop___closed__1_value;
static const lean_string_object lp_sdf_loop___closed__2_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 3, .m_capacity = 3, .m_length = 2, .m_data = ": "};
static const lean_object* lp_sdf_loop___closed__2 = (const lean_object*)&lp_sdf_loop___closed__2_value;
static const lean_string_object lp_sdf_loop___closed__3_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 4, .m_capacity = 4, .m_length = 3, .m_data = "\n  "};
static const lean_object* lp_sdf_loop___closed__3 = (const lean_object*)&lp_sdf_loop___closed__3_value;
static const lean_string_object lp_sdf_loop___closed__4_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 6, .m_capacity = 6, .m_length = 5, .m_data = "sdf: "};
static const lean_object* lp_sdf_loop___closed__4 = (const lean_object*)&lp_sdf_loop___closed__4_value;
static const lean_string_object lp_sdf_loop___closed__5_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 9, .m_capacity = 9, .m_length = 8, .m_data = " cases, "};
static const lean_object* lp_sdf_loop___closed__5 = (const lean_object*)&lp_sdf_loop___closed__5_value;
static const lean_string_object lp_sdf_loop___closed__6_value = {.m_header = {.m_rc = 0, .m_cs_sz = 0, .m_other = 0, .m_tag = 249}, .m_size = 7, .m_capacity = 7, .m_length = 6, .m_data = " wrong"};
static const lean_object* lp_sdf_loop___closed__6 = (const lean_object*)&lp_sdf_loop___closed__6_value;
LEAN_EXPORT lean_object* lp_sdf_loop___boxed__const__1;
LEAN_EXPORT lean_object* lp_sdf_loop___boxed__const__2;
lean_object* l___private_Init_Data_String_Slice_0__String_Slice_dropEndWhile_go___at___00String_trimRight_spec__0(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_loop(lean_object*, lean_object*, lean_object*);
uint8_t lean_nat_dec_lt(lean_object*, lean_object*);
lean_object* l_List_head_x21___redArg(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_sdf_loop___boxed(lean_object*, lean_object*, lean_object*, lean_object*);
lean_object* lean_get_stdin();
LEAN_EXPORT lean_object* _lean_main();
LEAN_EXPORT lean_object* lp_sdf_main___boxed(lean_object*);
LEAN_EXPORT lean_object* lp_sdf_split(lean_object* x_1, lean_object* x_2) {
_start:
{
lean_object* x_3; lean_object* x_4; uint8_t x_5; 
x_3 = lean_string_utf8_byte_size(x_1);
x_4 = lean_unsigned_to_nat(0u);
x_5 = lean_nat_dec_eq(x_3, x_4);
if (x_5 == 0)
{
lean_object* x_6; uint8_t x_7; 
x_6 = ((lean_object*)(lp_sdf_split___closed__0));
x_7 = lean_string_dec_eq(x_2, x_6);
if (x_7 == 0)
{
lean_object* x_8; lean_object* x_9; 
x_8 = lean_box(0);
x_9 = l_String_splitOnAux(x_1, x_2, x_4, x_4, x_4, x_8);
lean_dec_ref(x_1);
return x_9;
}
else
{
lean_object* x_10; lean_object* x_11; 
x_10 = lean_box(0);
x_11 = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(x_11, 0, x_1);
lean_ctor_set(x_11, 1, x_10);
return x_11;
}
}
else
{
lean_object* x_12; 
lean_dec_ref(x_1);
x_12 = lean_box(0);
return x_12;
}
}
}
LEAN_EXPORT lean_object* lp_sdf_split___boxed(lean_object* x_1, lean_object* x_2) {
_start:
{
lean_object* x_3; 
x_3 = lp_sdf_split(x_1, x_2);
lean_dec_ref(x_2);
return x_3;
}
}
LEAN_EXPORT lean_object* lp_sdf_parseLine(lean_object* x_1) {
_start:
{
uint32_t x_2; lean_object* x_15; lean_object* x_16; lean_object* x_17; lean_object* x_18; 
x_15 = lean_unsigned_to_nat(0u);
x_16 = lean_string_utf8_byte_size(x_1);
lean_inc_ref(x_1);
x_17 = lean_alloc_ctor(0, 3, 0);
lean_ctor_set(x_17, 0, x_1);
lean_ctor_set(x_17, 1, x_15);
lean_ctor_set(x_17, 2, x_16);
x_18 = l_String_Slice_Pos_get_x3f(x_17, x_15);
lean_dec_ref(x_17);
if (lean_obj_tag(x_18) == 0)
{
uint32_t x_19; 
x_19 = 65;
x_2 = x_19;
goto block_14;
}
else
{
lean_object* x_20; uint32_t x_21; 
x_20 = lean_ctor_get(x_18, 0);
lean_inc(x_20);
lean_dec_ref(x_18);
x_21 = lean_unbox_uint32(x_20);
lean_dec(x_20);
x_2 = x_21;
goto block_14;
}
block_14:
{
lean_object* x_3; lean_object* x_4; lean_object* x_5; lean_object* x_6; lean_object* x_7; lean_object* x_8; lean_object* x_9; lean_object* x_10; lean_object* x_11; lean_object* x_12; lean_object* x_13; 
x_3 = lean_unsigned_to_nat(1u);
x_4 = lean_unsigned_to_nat(0u);
x_5 = lean_string_utf8_byte_size(x_1);
lean_inc_ref(x_1);
x_6 = lean_alloc_ctor(0, 3, 0);
lean_ctor_set(x_6, 0, x_1);
lean_ctor_set(x_6, 1, x_4);
lean_ctor_set(x_6, 2, x_5);
x_7 = l_String_Slice_Pos_nextn(x_6, x_4, x_3);
lean_dec_ref(x_6);
x_8 = lean_alloc_ctor(0, 3, 0);
lean_ctor_set(x_8, 0, x_1);
lean_ctor_set(x_8, 1, x_7);
lean_ctor_set(x_8, 2, x_5);
x_9 = l_String_Slice_toString(x_8);
lean_dec_ref(x_8);
x_10 = lean_string_utf8_byte_size(x_9);
x_11 = lean_alloc_ctor(0, 3, 0);
lean_ctor_set(x_11, 0, x_9);
lean_ctor_set(x_11, 1, x_4);
lean_ctor_set(x_11, 2, x_10);
x_12 = l_String_Slice_toNat_x21(x_11);
lean_dec_ref(x_11);
x_13 = lean_alloc_ctor(0, 1, 4);
lean_ctor_set(x_13, 0, x_12);
lean_ctor_set_uint32(x_13, sizeof(void*)*1, x_2);
return x_13;
}
}
}
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00size_spec__0(lean_object* x_1, lean_object* x_2) {
_start:
{
if (lean_obj_tag(x_1) == 0)
{
lean_object* x_3; 
x_3 = l_List_reverse___redArg(x_2);
return x_3;
}
else
{
uint8_t x_4; 
x_4 = !lean_is_exclusive(x_1);
if (x_4 == 0)
{
lean_object* x_5; lean_object* x_6; lean_object* x_7; 
x_5 = lean_ctor_get(x_1, 0);
x_6 = lean_ctor_get(x_1, 1);
x_7 = lean_ctor_get(x_5, 0);
lean_inc(x_7);
lean_dec(x_5);
lean_ctor_set(x_1, 1, x_2);
lean_ctor_set(x_1, 0, x_7);
{
lean_object* _tmp_0 = x_6;
lean_object* _tmp_1 = x_1;
x_1 = _tmp_0;
x_2 = _tmp_1;
}
goto _start;
}
else
{
lean_object* x_9; lean_object* x_10; lean_object* x_11; lean_object* x_12; 
x_9 = lean_ctor_get(x_1, 0);
x_10 = lean_ctor_get(x_1, 1);
lean_inc(x_10);
lean_inc(x_9);
lean_dec(x_1);
x_11 = lean_ctor_get(x_9, 0);
lean_inc(x_11);
lean_dec(x_9);
x_12 = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(x_12, 0, x_11);
lean_ctor_set(x_12, 1, x_2);
x_1 = x_10;
x_2 = x_12;
goto _start;
}
}
}
}
LEAN_EXPORT lean_object* lp_sdf_List_foldr___at___00List_sum___at___00size_spec__1_spec__1(lean_object* x_1, lean_object* x_2) {
_start:
{
if (lean_obj_tag(x_2) == 0)
{
lean_inc(x_1);
return x_1;
}
else
{
lean_object* x_3; lean_object* x_4; lean_object* x_5; lean_object* x_6; 
x_3 = lean_ctor_get(x_2, 0);
x_4 = lean_ctor_get(x_2, 1);
x_5 = lp_sdf_List_foldr___at___00List_sum___at___00size_spec__1_spec__1(x_1, x_4);
x_6 = lean_nat_add(x_3, x_5);
lean_dec(x_5);
return x_6;
}
}
}
LEAN_EXPORT lean_object* lp_sdf_List_foldr___at___00List_sum___at___00size_spec__1_spec__1___boxed(lean_object* x_1, lean_object* x_2) {
_start:
{
lean_object* x_3; 
x_3 = lp_sdf_List_foldr___at___00List_sum___at___00size_spec__1_spec__1(x_1, x_2);
lean_dec(x_2);
lean_dec(x_1);
return x_3;
}
}
LEAN_EXPORT lean_object* lp_sdf_List_sum___at___00size_spec__1(lean_object* x_1) {
_start:
{
lean_object* x_2; lean_object* x_3; 
x_2 = lean_unsigned_to_nat(0u);
x_3 = lp_sdf_List_foldr___at___00List_sum___at___00size_spec__1_spec__1(x_2, x_1);
return x_3;
}
}
LEAN_EXPORT lean_object* lp_sdf_List_sum___at___00size_spec__1___boxed(lean_object* x_1) {
_start:
{
lean_object* x_2; 
x_2 = lp_sdf_List_sum___at___00size_spec__1(x_1);
lean_dec(x_1);
return x_2;
}
}
LEAN_EXPORT lean_object* lp_sdf_size(lean_object* x_1) {
_start:
{
lean_object* x_2; lean_object* x_3; lean_object* x_4; 
x_2 = lean_box(0);
x_3 = lp_sdf_List_mapTR_loop___at___00size_spec__0(x_1, x_2);
x_4 = lp_sdf_List_sum___at___00size_spec__1(x_3);
lean_dec(x_3);
return x_4;
}
}
LEAN_EXPORT uint8_t lp_sdf_model___lam__0(lean_object* x_1) {
_start:
{
uint32_t x_2; uint32_t x_3; uint8_t x_4; 
x_2 = lean_ctor_get_uint32(x_1, sizeof(void*)*1);
x_3 = 84;
x_4 = lean_uint32_dec_eq(x_2, x_3);
return x_4;
}
}
LEAN_EXPORT lean_object* lp_sdf_model___lam__0___boxed(lean_object* x_1) {
_start:
{
uint8_t x_2; lean_object* x_3; 
x_2 = lp_sdf_model___lam__0(x_1);
lean_dec_ref(x_1);
x_3 = lean_box(x_2);
return x_3;
}
}
LEAN_EXPORT uint8_t lp_sdf_model___lam__1(lean_object* x_1) {
_start:
{
uint32_t x_2; uint32_t x_3; uint8_t x_4; 
x_2 = lean_ctor_get_uint32(x_1, sizeof(void*)*1);
x_3 = 66;
x_4 = lean_uint32_dec_eq(x_2, x_3);
return x_4;
}
}
LEAN_EXPORT lean_object* lp_sdf_model___lam__1___boxed(lean_object* x_1) {
_start:
{
uint8_t x_2; lean_object* x_3; 
x_2 = lp_sdf_model___lam__1(x_1);
lean_dec_ref(x_1);
x_3 = lean_box(x_2);
return x_3;
}
}
LEAN_EXPORT lean_object* lp_sdf_model(lean_object* x_1) {
_start:
{
lean_object* x_2; lean_object* x_3; lean_object* x_4; 
x_2 = ((lean_object*)(lp_sdf_model___closed__0));
x_3 = ((lean_object*)(lp_sdf_model___closed__1));
x_4 = lp_sdf_Sdf_records___redArg(x_2, x_3, x_1);
return x_4;
}
}
LEAN_EXPORT lean_object* lp_sdf_report(lean_object* x_1, lean_object* x_2, lean_object* x_3, lean_object* x_4) {
_start:
{
if (lean_obj_tag(x_4) == 0)
{
lean_object* x_5; 
lean_dec(x_2);
lean_dec(x_1);
x_5 = lean_box(0);
return x_5;
}
else
{
uint8_t x_6; 
x_6 = !lean_is_exclusive(x_4);
if (x_6 == 0)
{
lean_object* x_7; lean_object* x_8; lean_object* x_9; lean_object* x_10; lean_object* x_11; lean_object* x_12; lean_object* x_13; lean_object* x_14; lean_object* x_15; lean_object* x_16; lean_object* x_17; lean_object* x_18; lean_object* x_19; lean_object* x_20; lean_object* x_21; lean_object* x_22; lean_object* x_23; lean_object* x_24; lean_object* x_25; lean_object* x_26; lean_object* x_27; 
x_7 = lean_ctor_get(x_4, 0);
x_8 = lean_ctor_get(x_4, 1);
lean_inc(x_1);
x_9 = l_Nat_reprFast(x_1);
x_10 = ((lean_object*)(lp_sdf_report___closed__0));
x_11 = lean_string_append(x_9, x_10);
lean_inc(x_2);
x_12 = l_Nat_reprFast(x_2);
x_13 = lean_string_append(x_11, x_12);
lean_dec_ref(x_12);
x_14 = lean_string_append(x_13, x_10);
x_15 = lean_unsigned_to_nat(1u);
x_16 = lean_nat_add(x_3, x_15);
x_17 = l_Nat_reprFast(x_16);
x_18 = lean_string_append(x_14, x_17);
lean_dec_ref(x_17);
x_19 = lean_string_append(x_18, x_10);
lean_inc(x_7);
x_20 = lp_sdf_size(x_7);
lean_inc(x_20);
x_21 = l_Nat_reprFast(x_20);
x_22 = lean_string_append(x_19, x_21);
lean_dec_ref(x_21);
x_23 = lean_nat_add(x_1, x_15);
lean_dec(x_1);
x_24 = lean_nat_add(x_2, x_20);
lean_dec(x_20);
lean_dec(x_2);
x_25 = l_List_lengthTR___redArg(x_7);
lean_dec(x_7);
x_26 = lean_nat_add(x_3, x_25);
lean_dec(x_25);
x_27 = lp_sdf_report(x_23, x_24, x_26, x_8);
lean_dec(x_26);
lean_ctor_set(x_4, 1, x_27);
lean_ctor_set(x_4, 0, x_22);
return x_4;
}
else
{
lean_object* x_28; lean_object* x_29; lean_object* x_30; lean_object* x_31; lean_object* x_32; lean_object* x_33; lean_object* x_34; lean_object* x_35; lean_object* x_36; lean_object* x_37; lean_object* x_38; lean_object* x_39; lean_object* x_40; lean_object* x_41; lean_object* x_42; lean_object* x_43; lean_object* x_44; lean_object* x_45; lean_object* x_46; lean_object* x_47; lean_object* x_48; lean_object* x_49; 
x_28 = lean_ctor_get(x_4, 0);
x_29 = lean_ctor_get(x_4, 1);
lean_inc(x_29);
lean_inc(x_28);
lean_dec(x_4);
lean_inc(x_1);
x_30 = l_Nat_reprFast(x_1);
x_31 = ((lean_object*)(lp_sdf_report___closed__0));
x_32 = lean_string_append(x_30, x_31);
lean_inc(x_2);
x_33 = l_Nat_reprFast(x_2);
x_34 = lean_string_append(x_32, x_33);
lean_dec_ref(x_33);
x_35 = lean_string_append(x_34, x_31);
x_36 = lean_unsigned_to_nat(1u);
x_37 = lean_nat_add(x_3, x_36);
x_38 = l_Nat_reprFast(x_37);
x_39 = lean_string_append(x_35, x_38);
lean_dec_ref(x_38);
x_40 = lean_string_append(x_39, x_31);
lean_inc(x_28);
x_41 = lp_sdf_size(x_28);
lean_inc(x_41);
x_42 = l_Nat_reprFast(x_41);
x_43 = lean_string_append(x_40, x_42);
lean_dec_ref(x_42);
x_44 = lean_nat_add(x_1, x_36);
lean_dec(x_1);
x_45 = lean_nat_add(x_2, x_41);
lean_dec(x_41);
lean_dec(x_2);
x_46 = l_List_lengthTR___redArg(x_28);
lean_dec(x_28);
x_47 = lean_nat_add(x_3, x_46);
lean_dec(x_46);
x_48 = lp_sdf_report(x_44, x_45, x_47, x_29);
lean_dec(x_47);
x_49 = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(x_49, 0, x_43);
lean_ctor_set(x_49, 1, x_48);
return x_49;
}
}
}
}
LEAN_EXPORT lean_object* lp_sdf_report___boxed(lean_object* x_1, lean_object* x_2, lean_object* x_3, lean_object* x_4) {
_start:
{
lean_object* x_5; 
x_5 = lp_sdf_report(x_1, x_2, x_3, x_4);
lean_dec(x_3);
return x_5;
}
}
LEAN_EXPORT lean_object* lp_sdf_modelReader(lean_object* x_1, lean_object* x_2) {
_start:
{
if (lean_obj_tag(x_2) == 0)
{
lean_object* x_3; 
lean_dec(x_1);
x_3 = lean_box(0);
return x_3;
}
else
{
uint8_t x_4; 
x_4 = !lean_is_exclusive(x_2);
if (x_4 == 0)
{
lean_object* x_5; lean_object* x_6; lean_object* x_7; lean_object* x_8; lean_object* x_9; lean_object* x_10; lean_object* x_11; lean_object* x_12; uint8_t x_13; 
x_5 = lean_ctor_get(x_2, 0);
x_6 = lean_ctor_get(x_2, 1);
x_7 = ((lean_object*)(lp_sdf_model___closed__0));
x_8 = ((lean_object*)(lp_sdf_model___closed__1));
lean_inc(x_5);
x_9 = lp_sdf_Sdf_body___redArg(x_7, x_5);
x_10 = lp_sdf_size(x_5);
x_11 = lean_nat_add(x_1, x_10);
lean_dec(x_10);
x_12 = lp_sdf_modelReader(x_11, x_6);
lean_inc(x_9);
x_13 = l_List_all___redArg(x_9, x_8);
if (x_13 == 0)
{
lean_object* x_14; lean_object* x_15; 
x_14 = lp_sdf_size(x_9);
x_15 = lean_alloc_ctor(0, 2, 0);
lean_ctor_set(x_15, 0, x_1);
lean_ctor_set(x_15, 1, x_14);
lean_ctor_set(x_2, 1, x_12);
lean_ctor_set(x_2, 0, x_15);
return x_2;
}
else
{
lean_dec(x_9);
lean_free_object(x_2);
lean_dec(x_1);
return x_12;
}
}
else
{
lean_object* x_16; lean_object* x_17; lean_object* x_18; lean_object* x_19; lean_object* x_20; lean_object* x_21; lean_object* x_22; lean_object* x_23; uint8_t x_24; 
x_16 = lean_ctor_get(x_2, 0);
x_17 = lean_ctor_get(x_2, 1);
lean_inc(x_17);
lean_inc(x_16);
lean_dec(x_2);
x_18 = ((lean_object*)(lp_sdf_model___closed__0));
x_19 = ((lean_object*)(lp_sdf_model___closed__1));
lean_inc(x_16);
x_20 = lp_sdf_Sdf_body___redArg(x_18, x_16);
x_21 = lp_sdf_size(x_16);
x_22 = lean_nat_add(x_1, x_21);
lean_dec(x_21);
x_23 = lp_sdf_modelReader(x_22, x_17);
lean_inc(x_20);
x_24 = l_List_all___redArg(x_20, x_19);
if (x_24 == 0)
{
lean_object* x_25; lean_object* x_26; lean_object* x_27; 
x_25 = lp_sdf_size(x_20);
x_26 = lean_alloc_ctor(0, 2, 0);
lean_ctor_set(x_26, 0, x_1);
lean_ctor_set(x_26, 1, x_25);
x_27 = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(x_27, 0, x_26);
lean_ctor_set(x_27, 1, x_23);
return x_27;
}
else
{
lean_dec(x_20);
lean_dec(x_1);
return x_23;
}
}
}
}
}
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00readerReport_spec__0(lean_object* x_1, lean_object* x_2) {
_start:
{
if (lean_obj_tag(x_1) == 0)
{
lean_object* x_3; 
x_3 = l_List_reverse___redArg(x_2);
return x_3;
}
else
{
uint8_t x_4; 
x_4 = !lean_is_exclusive(x_1);
if (x_4 == 0)
{
lean_object* x_5; lean_object* x_6; lean_object* x_7; lean_object* x_8; 
x_5 = lean_ctor_get(x_1, 0);
x_6 = lean_ctor_get(x_1, 1);
x_7 = lean_ctor_get(x_5, 1);
lean_inc(x_7);
lean_dec(x_5);
x_8 = l_Nat_reprFast(x_7);
lean_ctor_set(x_1, 1, x_2);
lean_ctor_set(x_1, 0, x_8);
{
lean_object* _tmp_0 = x_6;
lean_object* _tmp_1 = x_1;
x_1 = _tmp_0;
x_2 = _tmp_1;
}
goto _start;
}
else
{
lean_object* x_10; lean_object* x_11; lean_object* x_12; lean_object* x_13; lean_object* x_14; 
x_10 = lean_ctor_get(x_1, 0);
x_11 = lean_ctor_get(x_1, 1);
lean_inc(x_11);
lean_inc(x_10);
lean_dec(x_1);
x_12 = lean_ctor_get(x_10, 1);
lean_inc(x_12);
lean_dec(x_10);
x_13 = l_Nat_reprFast(x_12);
x_14 = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(x_14, 0, x_13);
lean_ctor_set(x_14, 1, x_2);
x_1 = x_11;
x_2 = x_14;
goto _start;
}
}
}
}
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00readerReport_spec__1(lean_object* x_1, lean_object* x_2) {
_start:
{
if (lean_obj_tag(x_1) == 0)
{
lean_object* x_3; 
x_3 = l_List_reverse___redArg(x_2);
return x_3;
}
else
{
uint8_t x_4; 
x_4 = !lean_is_exclusive(x_1);
if (x_4 == 0)
{
lean_object* x_5; lean_object* x_6; lean_object* x_7; lean_object* x_8; lean_object* x_9; lean_object* x_10; lean_object* x_11; lean_object* x_12; lean_object* x_13; 
x_5 = lean_ctor_get(x_1, 0);
x_6 = lean_ctor_get(x_1, 1);
x_7 = lean_ctor_get(x_5, 0);
lean_inc(x_7);
x_8 = lean_ctor_get(x_5, 1);
lean_inc(x_8);
lean_dec(x_5);
x_9 = l_Nat_reprFast(x_7);
x_10 = ((lean_object*)(lp_sdf_report___closed__0));
x_11 = lean_string_append(x_9, x_10);
x_12 = l_Nat_reprFast(x_8);
x_13 = lean_string_append(x_11, x_12);
lean_dec_ref(x_12);
lean_ctor_set(x_1, 1, x_2);
lean_ctor_set(x_1, 0, x_13);
{
lean_object* _tmp_0 = x_6;
lean_object* _tmp_1 = x_1;
x_1 = _tmp_0;
x_2 = _tmp_1;
}
goto _start;
}
else
{
lean_object* x_15; lean_object* x_16; lean_object* x_17; lean_object* x_18; lean_object* x_19; lean_object* x_20; lean_object* x_21; lean_object* x_22; lean_object* x_23; lean_object* x_24; 
x_15 = lean_ctor_get(x_1, 0);
x_16 = lean_ctor_get(x_1, 1);
lean_inc(x_16);
lean_inc(x_15);
lean_dec(x_1);
x_17 = lean_ctor_get(x_15, 0);
lean_inc(x_17);
x_18 = lean_ctor_get(x_15, 1);
lean_inc(x_18);
lean_dec(x_15);
x_19 = l_Nat_reprFast(x_17);
x_20 = ((lean_object*)(lp_sdf_report___closed__0));
x_21 = lean_string_append(x_19, x_20);
x_22 = l_Nat_reprFast(x_18);
x_23 = lean_string_append(x_21, x_22);
lean_dec_ref(x_22);
x_24 = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(x_24, 0, x_23);
lean_ctor_set(x_24, 1, x_2);
x_1 = x_16;
x_2 = x_24;
goto _start;
}
}
}
}
LEAN_EXPORT lean_object* lp_sdf_readerReport(lean_object* x_1) {
_start:
{
lean_object* x_2; lean_object* x_3; lean_object* x_4; lean_object* x_5; lean_object* x_6; lean_object* x_7; lean_object* x_8; lean_object* x_9; lean_object* x_10; lean_object* x_11; lean_object* x_12; lean_object* x_13; lean_object* x_14; lean_object* x_15; lean_object* x_16; lean_object* x_17; lean_object* x_18; lean_object* x_19; lean_object* x_20; lean_object* x_21; lean_object* x_22; 
x_2 = ((lean_object*)(lp_sdf_model___closed__0));
x_3 = lean_unsigned_to_nat(0u);
x_4 = lp_sdf_Sdf_blocks___redArg(x_2, x_1);
x_5 = lp_sdf_modelReader(x_3, x_4);
x_6 = ((lean_object*)(lp_sdf_readerReport___closed__0));
x_7 = lean_box(0);
lean_inc(x_5);
x_8 = lp_sdf_List_mapTR_loop___at___00readerReport_spec__0(x_5, x_7);
x_9 = l_String_intercalate(x_6, x_8);
lean_inc(x_5);
x_10 = lp_sdf_List_mapTR_loop___at___00readerReport_spec__1(x_5, x_7);
x_11 = l_String_intercalate(x_6, x_10);
x_12 = ((lean_object*)(lp_sdf_readerReport___closed__1));
lean_inc_ref(x_9);
x_13 = lean_string_append(x_9, x_12);
x_14 = lean_string_append(x_13, x_9);
lean_dec_ref(x_9);
x_15 = lean_string_append(x_14, x_12);
x_16 = lean_string_append(x_15, x_11);
lean_dec_ref(x_11);
x_17 = lean_string_append(x_16, x_12);
x_18 = l_List_lengthTR___redArg(x_5);
lean_dec(x_5);
x_19 = l_Nat_reprFast(x_18);
x_20 = lean_string_append(x_17, x_19);
x_21 = lean_string_append(x_20, x_12);
x_22 = lean_string_append(x_21, x_19);
lean_dec_ref(x_19);
return x_22;
}
}
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00verdict_spec__4(lean_object* x_1, lean_object* x_2, lean_object* x_3) {
_start:
{
if (lean_obj_tag(x_2) == 0)
{
lean_object* x_4; 
x_4 = l_List_reverse___redArg(x_3);
return x_4;
}
else
{
uint8_t x_5; 
x_5 = !lean_is_exclusive(x_2);
if (x_5 == 0)
{
lean_object* x_6; lean_object* x_7; lean_object* x_8; lean_object* x_9; lean_object* x_10; 
x_6 = lean_ctor_get(x_2, 0);
x_7 = lean_ctor_get(x_2, 1);
x_8 = ((lean_object*)(lp_sdf_readerReport___closed__0));
x_9 = l_List_drop___redArg(x_6, x_1);
x_10 = l_String_intercalate(x_8, x_9);
lean_ctor_set(x_2, 1, x_3);
lean_ctor_set(x_2, 0, x_10);
{
lean_object* _tmp_1 = x_7;
lean_object* _tmp_2 = x_2;
x_2 = _tmp_1;
x_3 = _tmp_2;
}
goto _start;
}
else
{
lean_object* x_12; lean_object* x_13; lean_object* x_14; lean_object* x_15; lean_object* x_16; lean_object* x_17; 
x_12 = lean_ctor_get(x_2, 0);
x_13 = lean_ctor_get(x_2, 1);
lean_inc(x_13);
lean_inc(x_12);
lean_dec(x_2);
x_14 = ((lean_object*)(lp_sdf_readerReport___closed__0));
x_15 = l_List_drop___redArg(x_12, x_1);
x_16 = l_String_intercalate(x_14, x_15);
x_17 = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(x_17, 0, x_16);
lean_ctor_set(x_17, 1, x_3);
x_2 = x_13;
x_3 = x_17;
goto _start;
}
}
}
}
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00verdict_spec__4___boxed(lean_object* x_1, lean_object* x_2, lean_object* x_3) {
_start:
{
lean_object* x_4; 
x_4 = lp_sdf_List_mapTR_loop___at___00verdict_spec__4(x_1, x_2, x_3);
lean_dec(x_1);
return x_4;
}
}
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00verdict_spec__0(lean_object* x_1, lean_object* x_2) {
_start:
{
if (lean_obj_tag(x_1) == 0)
{
lean_object* x_3; 
x_3 = l_List_reverse___redArg(x_2);
return x_3;
}
else
{
uint8_t x_4; 
x_4 = !lean_is_exclusive(x_1);
if (x_4 == 0)
{
lean_object* x_5; lean_object* x_6; lean_object* x_7; 
x_5 = lean_ctor_get(x_1, 0);
x_6 = lean_ctor_get(x_1, 1);
x_7 = lp_sdf_parseLine(x_5);
lean_ctor_set(x_1, 1, x_2);
lean_ctor_set(x_1, 0, x_7);
{
lean_object* _tmp_0 = x_6;
lean_object* _tmp_1 = x_1;
x_1 = _tmp_0;
x_2 = _tmp_1;
}
goto _start;
}
else
{
lean_object* x_9; lean_object* x_10; lean_object* x_11; lean_object* x_12; 
x_9 = lean_ctor_get(x_1, 0);
x_10 = lean_ctor_get(x_1, 1);
lean_inc(x_10);
lean_inc(x_9);
lean_dec(x_1);
x_11 = lp_sdf_parseLine(x_9);
x_12 = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(x_12, 0, x_11);
lean_ctor_set(x_12, 1, x_2);
x_1 = x_10;
x_2 = x_12;
goto _start;
}
}
}
}
LEAN_EXPORT lean_object* lp_sdf___private_Init_Data_List_Impl_0__List_flatMapTR_go___at___00verdict_spec__1(lean_object* x_1, lean_object* x_2) {
_start:
{
if (lean_obj_tag(x_1) == 0)
{
lean_object* x_3; 
x_3 = lean_array_to_list(x_2);
return x_3;
}
else
{
lean_object* x_4; lean_object* x_5; lean_object* x_6; 
x_4 = lean_ctor_get(x_1, 0);
lean_inc(x_4);
x_5 = lean_ctor_get(x_1, 1);
lean_inc(x_5);
lean_dec_ref(x_1);
x_6 = l_List_foldl___at___00Array_appendList_spec__0___redArg(x_2, x_4);
x_1 = x_5;
x_2 = x_6;
goto _start;
}
}
}
static lean_object* _init_lp_sdf_List_mapTR_loop___at___00verdict_spec__5___closed__0(void) {
_start:
{
lean_object* x_1; lean_object* x_2; 
x_1 = lean_unsigned_to_nat(0u);
x_2 = lean_mk_empty_array_with_capacity(x_1);
return x_2;
}
}
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00verdict_spec__5(lean_object* x_1, lean_object* x_2, lean_object* x_3) {
_start:
{
if (lean_obj_tag(x_2) == 0)
{
lean_object* x_4; 
lean_dec(x_1);
x_4 = l_List_reverse___redArg(x_3);
return x_4;
}
else
{
uint8_t x_5; 
x_5 = !lean_is_exclusive(x_2);
if (x_5 == 0)
{
lean_object* x_6; lean_object* x_7; lean_object* x_8; lean_object* x_9; lean_object* x_10; lean_object* x_11; lean_object* x_12; lean_object* x_13; lean_object* x_14; lean_object* x_15; lean_object* x_16; lean_object* x_17; lean_object* x_18; lean_object* x_19; lean_object* x_20; lean_object* x_21; lean_object* x_22; 
x_6 = lean_ctor_get(x_2, 0);
x_7 = lean_ctor_get(x_2, 1);
x_8 = lean_obj_once(&lp_sdf_List_mapTR_loop___at___00verdict_spec__5___closed__0, &lp_sdf_List_mapTR_loop___at___00verdict_spec__5___closed__0_once, _init_lp_sdf_List_mapTR_loop___at___00verdict_spec__5___closed__0);
lean_inc(x_6);
lean_inc(x_1);
x_9 = l___private_Init_Data_List_Impl_0__List_takeTR_go___redArg(x_1, x_1, x_6, x_8);
x_10 = lp_sdf___private_Init_Data_List_Impl_0__List_flatMapTR_go___at___00verdict_spec__1(x_9, x_8);
x_11 = l_Nat_reprFast(x_6);
x_12 = ((lean_object*)(lp_sdf_report___closed__0));
x_13 = lean_string_append(x_11, x_12);
lean_inc(x_10);
x_14 = lp_sdf_size(x_10);
x_15 = l_Nat_reprFast(x_14);
x_16 = lean_string_append(x_13, x_15);
lean_dec_ref(x_15);
x_17 = lean_string_append(x_16, x_12);
x_18 = l_List_lengthTR___redArg(x_10);
lean_dec(x_10);
x_19 = lean_unsigned_to_nat(1u);
x_20 = lean_nat_add(x_18, x_19);
lean_dec(x_18);
x_21 = l_Nat_reprFast(x_20);
x_22 = lean_string_append(x_17, x_21);
lean_dec_ref(x_21);
lean_ctor_set(x_2, 1, x_3);
lean_ctor_set(x_2, 0, x_22);
{
lean_object* _tmp_1 = x_7;
lean_object* _tmp_2 = x_2;
x_2 = _tmp_1;
x_3 = _tmp_2;
}
goto _start;
}
else
{
lean_object* x_24; lean_object* x_25; lean_object* x_26; lean_object* x_27; lean_object* x_28; lean_object* x_29; lean_object* x_30; lean_object* x_31; lean_object* x_32; lean_object* x_33; lean_object* x_34; lean_object* x_35; lean_object* x_36; lean_object* x_37; lean_object* x_38; lean_object* x_39; lean_object* x_40; lean_object* x_41; 
x_24 = lean_ctor_get(x_2, 0);
x_25 = lean_ctor_get(x_2, 1);
lean_inc(x_25);
lean_inc(x_24);
lean_dec(x_2);
x_26 = lean_obj_once(&lp_sdf_List_mapTR_loop___at___00verdict_spec__5___closed__0, &lp_sdf_List_mapTR_loop___at___00verdict_spec__5___closed__0_once, _init_lp_sdf_List_mapTR_loop___at___00verdict_spec__5___closed__0);
lean_inc(x_24);
lean_inc(x_1);
x_27 = l___private_Init_Data_List_Impl_0__List_takeTR_go___redArg(x_1, x_1, x_24, x_26);
x_28 = lp_sdf___private_Init_Data_List_Impl_0__List_flatMapTR_go___at___00verdict_spec__1(x_27, x_26);
x_29 = l_Nat_reprFast(x_24);
x_30 = ((lean_object*)(lp_sdf_report___closed__0));
x_31 = lean_string_append(x_29, x_30);
lean_inc(x_28);
x_32 = lp_sdf_size(x_28);
x_33 = l_Nat_reprFast(x_32);
x_34 = lean_string_append(x_31, x_33);
lean_dec_ref(x_33);
x_35 = lean_string_append(x_34, x_30);
x_36 = l_List_lengthTR___redArg(x_28);
lean_dec(x_28);
x_37 = lean_unsigned_to_nat(1u);
x_38 = lean_nat_add(x_36, x_37);
lean_dec(x_36);
x_39 = l_Nat_reprFast(x_38);
x_40 = lean_string_append(x_35, x_39);
lean_dec_ref(x_39);
x_41 = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(x_41, 0, x_40);
lean_ctor_set(x_41, 1, x_3);
x_2 = x_25;
x_3 = x_41;
goto _start;
}
}
}
}
LEAN_EXPORT lean_object* lp_sdf_List_mapTR_loop___at___00verdict_spec__3(lean_object* x_1, lean_object* x_2) {
_start:
{
if (lean_obj_tag(x_1) == 0)
{
lean_object* x_3; 
x_3 = l_List_reverse___redArg(x_2);
return x_3;
}
else
{
uint8_t x_4; 
x_4 = !lean_is_exclusive(x_1);
if (x_4 == 0)
{
lean_object* x_5; lean_object* x_6; lean_object* x_7; lean_object* x_8; 
x_5 = lean_ctor_get(x_1, 0);
x_6 = lean_ctor_get(x_1, 1);
x_7 = lean_unsigned_to_nat(1u);
x_8 = lean_nat_add(x_5, x_7);
lean_dec(x_5);
lean_ctor_set(x_1, 1, x_2);
lean_ctor_set(x_1, 0, x_8);
{
lean_object* _tmp_0 = x_6;
lean_object* _tmp_1 = x_1;
x_1 = _tmp_0;
x_2 = _tmp_1;
}
goto _start;
}
else
{
lean_object* x_10; lean_object* x_11; lean_object* x_12; lean_object* x_13; lean_object* x_14; 
x_10 = lean_ctor_get(x_1, 0);
x_11 = lean_ctor_get(x_1, 1);
lean_inc(x_11);
lean_inc(x_10);
lean_dec(x_1);
x_12 = lean_unsigned_to_nat(1u);
x_13 = lean_nat_add(x_10, x_12);
lean_dec(x_10);
x_14 = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(x_14, 0, x_13);
lean_ctor_set(x_14, 1, x_2);
x_1 = x_11;
x_2 = x_14;
goto _start;
}
}
}
}
LEAN_EXPORT lean_object* lp_sdf_List_foldl___at___00List_toString___at___00verdict_spec__2_spec__2(lean_object* x_1, lean_object* x_2) {
_start:
{
if (lean_obj_tag(x_2) == 0)
{
return x_1;
}
else
{
lean_object* x_3; lean_object* x_4; lean_object* x_5; lean_object* x_6; lean_object* x_7; 
x_3 = lean_ctor_get(x_2, 0);
x_4 = lean_ctor_get(x_2, 1);
x_5 = ((lean_object*)(lp_sdf_List_foldl___at___00List_toString___at___00verdict_spec__2_spec__2___closed__0));
x_6 = lean_string_append(x_1, x_5);
x_7 = lean_string_append(x_6, x_3);
x_1 = x_7;
x_2 = x_4;
goto _start;
}
}
}
LEAN_EXPORT lean_object* lp_sdf_List_foldl___at___00List_toString___at___00verdict_spec__2_spec__2___boxed(lean_object* x_1, lean_object* x_2) {
_start:
{
lean_object* x_3; 
x_3 = lp_sdf_List_foldl___at___00List_toString___at___00verdict_spec__2_spec__2(x_1, x_2);
lean_dec(x_2);
return x_3;
}
}
LEAN_EXPORT lean_object* lp_sdf_List_toString___at___00verdict_spec__2(lean_object* x_1) {
_start:
{
if (lean_obj_tag(x_1) == 0)
{
lean_object* x_2; 
x_2 = ((lean_object*)(lp_sdf_List_toString___at___00verdict_spec__2___closed__0));
return x_2;
}
else
{
lean_object* x_3; 
x_3 = lean_ctor_get(x_1, 1);
if (lean_obj_tag(x_3) == 0)
{
lean_object* x_4; lean_object* x_5; lean_object* x_6; lean_object* x_7; lean_object* x_8; 
x_4 = lean_ctor_get(x_1, 0);
x_5 = ((lean_object*)(lp_sdf_List_toString___at___00verdict_spec__2___closed__1));
x_6 = lean_string_append(x_5, x_4);
x_7 = ((lean_object*)(lp_sdf_List_toString___at___00verdict_spec__2___closed__2));
x_8 = lean_string_append(x_6, x_7);
return x_8;
}
else
{
lean_object* x_9; lean_object* x_10; lean_object* x_11; lean_object* x_12; uint32_t x_13; lean_object* x_14; 
x_9 = lean_ctor_get(x_1, 0);
x_10 = ((lean_object*)(lp_sdf_List_toString___at___00verdict_spec__2___closed__1));
x_11 = lean_string_append(x_10, x_9);
x_12 = lp_sdf_List_foldl___at___00List_toString___at___00verdict_spec__2_spec__2(x_11, x_3);
x_13 = 93;
x_14 = lean_string_push(x_12, x_13);
return x_14;
}
}
}
}
LEAN_EXPORT lean_object* lp_sdf_List_toString___at___00verdict_spec__2___boxed(lean_object* x_1) {
_start:
{
lean_object* x_2; 
x_2 = lp_sdf_List_toString___at___00verdict_spec__2(x_1);
lean_dec(x_1);
return x_2;
}
}
LEAN_EXPORT lean_object* lp_sdf_verdict(lean_object* x_1) {
_start:
{
lean_object* x_2; lean_object* x_3; lean_object* x_4; lean_object* x_5; 
x_2 = ((lean_object*)(lp_sdf_verdict___closed__0));
x_3 = lean_unsigned_to_nat(0u);
x_4 = lean_box(0);
x_5 = l_String_splitOnAux(x_1, x_2, x_3, x_3, x_3, x_4);
if (lean_obj_tag(x_5) == 1)
{
lean_object* x_6; 
x_6 = lean_ctor_get(x_5, 1);
lean_inc(x_6);
if (lean_obj_tag(x_6) == 1)
{
lean_object* x_7; 
x_7 = lean_ctor_get(x_6, 1);
lean_inc(x_7);
if (lean_obj_tag(x_7) == 1)
{
lean_object* x_8; 
x_8 = lean_ctor_get(x_7, 1);
lean_inc(x_8);
if (lean_obj_tag(x_8) == 1)
{
lean_object* x_9; 
x_9 = lean_ctor_get(x_8, 1);
lean_inc(x_9);
if (lean_obj_tag(x_9) == 1)
{
lean_object* x_10; 
x_10 = lean_ctor_get(x_9, 1);
lean_inc(x_10);
if (lean_obj_tag(x_10) == 0)
{
lean_object* x_11; lean_object* x_12; lean_object* x_13; lean_object* x_14; lean_object* x_15; lean_object* x_16; lean_object* x_17; lean_object* x_18; lean_object* x_19; lean_object* x_20; lean_object* x_21; lean_object* x_22; uint8_t x_23; 
x_11 = lean_ctor_get(x_5, 0);
lean_inc(x_11);
lean_dec_ref(x_5);
x_12 = lean_ctor_get(x_6, 0);
lean_inc(x_12);
lean_dec_ref(x_6);
x_13 = lean_ctor_get(x_7, 0);
lean_inc(x_13);
lean_dec_ref(x_7);
x_14 = lean_ctor_get(x_8, 0);
lean_inc(x_14);
lean_dec_ref(x_8);
x_15 = lean_ctor_get(x_9, 0);
lean_inc(x_15);
lean_dec_ref(x_9);
x_16 = ((lean_object*)(lp_sdf_readerReport___closed__0));
x_17 = lp_sdf_split(x_11, x_16);
x_18 = lp_sdf_List_mapTR_loop___at___00verdict_spec__0(x_17, x_4);
lean_inc(x_18);
x_19 = lp_sdf_model(x_18);
x_20 = l_List_lengthTR___redArg(x_19);
lean_inc(x_19);
x_21 = lp_sdf_report(x_3, x_3, x_3, x_19);
x_22 = lp_sdf_readerReport(x_18);
x_23 = lean_string_dec_eq(x_15, x_22);
lean_dec(x_15);
if (x_23 == 0)
{
lean_object* x_24; lean_object* x_25; 
lean_dec(x_21);
lean_dec(x_20);
lean_dec(x_19);
lean_dec(x_14);
lean_dec(x_13);
lean_dec(x_12);
x_24 = ((lean_object*)(lp_sdf_verdict___closed__1));
x_25 = lean_string_append(x_24, x_22);
lean_dec_ref(x_22);
return x_25;
}
else
{
lean_object* x_26; uint8_t x_27; 
lean_dec_ref(x_22);
x_26 = lp_sdf_split(x_12, x_16);
x_27 = l_List_beq___at___00Lean_Syntax_instBEqPreresolved_beq_spec__0(x_26, x_21);
lean_dec(x_26);
if (x_27 == 0)
{
lean_object* x_28; lean_object* x_29; lean_object* x_30; 
lean_dec(x_20);
lean_dec(x_19);
lean_dec(x_14);
lean_dec(x_13);
x_28 = ((lean_object*)(lp_sdf_verdict___closed__2));
x_29 = lp_sdf_List_toString___at___00verdict_spec__2(x_21);
lean_dec(x_21);
x_30 = lean_string_append(x_28, x_29);
lean_dec_ref(x_29);
return x_30;
}
else
{
lean_object* x_31; lean_object* x_32; lean_object* x_33; lean_object* x_41; lean_object* x_42; uint8_t x_43; 
lean_inc(x_20);
x_31 = l_List_range(x_20);
x_32 = lp_sdf_List_mapTR_loop___at___00verdict_spec__3(x_31, x_4);
x_41 = lp_sdf_split(x_13, x_16);
lean_inc(x_32);
x_42 = lp_sdf_List_mapTR_loop___at___00verdict_spec__5(x_19, x_32, x_10);
x_43 = l_List_beq___at___00Lean_Syntax_instBEqPreresolved_beq_spec__0(x_41, x_42);
lean_dec(x_41);
if (x_43 == 0)
{
lean_object* x_44; lean_object* x_45; lean_object* x_46; 
lean_dec(x_32);
lean_dec(x_21);
lean_dec(x_20);
lean_dec(x_14);
x_44 = ((lean_object*)(lp_sdf_verdict___closed__5));
x_45 = lp_sdf_List_toString___at___00verdict_spec__2(x_42);
lean_dec(x_42);
x_46 = lean_string_append(x_44, x_45);
lean_dec_ref(x_45);
return x_46;
}
else
{
uint8_t x_47; 
lean_dec(x_42);
x_47 = lean_nat_dec_eq(x_20, x_3);
lean_dec(x_20);
if (x_47 == 0)
{
lean_object* x_48; lean_object* x_49; 
x_48 = ((lean_object*)(lp_sdf_verdict___closed__6));
x_49 = l_String_splitOnAux(x_14, x_48, x_3, x_3, x_3, x_10);
lean_dec(x_14);
x_33 = x_49;
goto block_40;
}
else
{
lean_dec(x_14);
x_33 = x_10;
goto block_40;
}
}
block_40:
{
lean_object* x_34; uint8_t x_35; 
x_34 = lp_sdf_List_mapTR_loop___at___00verdict_spec__4(x_21, x_32, x_10);
lean_dec(x_21);
x_35 = l_List_beq___at___00Lean_Syntax_instBEqPreresolved_beq_spec__0(x_33, x_34);
lean_dec(x_33);
if (x_35 == 0)
{
lean_object* x_36; lean_object* x_37; lean_object* x_38; 
x_36 = ((lean_object*)(lp_sdf_verdict___closed__3));
x_37 = lp_sdf_List_toString___at___00verdict_spec__2(x_34);
lean_dec(x_34);
x_38 = lean_string_append(x_36, x_37);
lean_dec_ref(x_37);
return x_38;
}
else
{
lean_object* x_39; 
lean_dec(x_34);
x_39 = ((lean_object*)(lp_sdf_verdict___closed__4));
return x_39;
}
}
}
}
}
else
{
lean_object* x_50; 
lean_dec(x_10);
lean_dec_ref(x_9);
lean_dec_ref(x_8);
lean_dec_ref(x_7);
lean_dec_ref(x_6);
lean_dec_ref(x_5);
x_50 = ((lean_object*)(lp_sdf_verdict___closed__7));
return x_50;
}
}
else
{
lean_object* x_51; 
lean_dec_ref(x_8);
lean_dec(x_9);
lean_dec_ref(x_7);
lean_dec_ref(x_6);
lean_dec_ref(x_5);
x_51 = ((lean_object*)(lp_sdf_verdict___closed__7));
return x_51;
}
}
else
{
lean_object* x_52; 
lean_dec(x_8);
lean_dec_ref(x_7);
lean_dec_ref(x_6);
lean_dec_ref(x_5);
x_52 = ((lean_object*)(lp_sdf_verdict___closed__7));
return x_52;
}
}
else
{
lean_object* x_53; 
lean_dec(x_7);
lean_dec_ref(x_6);
lean_dec_ref(x_5);
x_53 = ((lean_object*)(lp_sdf_verdict___closed__7));
return x_53;
}
}
else
{
lean_object* x_54; 
lean_dec_ref(x_5);
lean_dec(x_6);
x_54 = ((lean_object*)(lp_sdf_verdict___closed__7));
return x_54;
}
}
else
{
lean_object* x_55; 
lean_dec(x_5);
x_55 = ((lean_object*)(lp_sdf_verdict___closed__7));
return x_55;
}
}
}
LEAN_EXPORT lean_object* lp_sdf_verdict___boxed(lean_object* x_1) {
_start:
{
lean_object* x_2; 
x_2 = lp_sdf_verdict(x_1);
lean_dec_ref(x_1);
return x_2;
}
}
LEAN_EXPORT lean_object* lp_sdf_IO_print___at___00IO_println___at___00loop_spec__0_spec__0(lean_object* x_1) {
_start:
{
lean_object* x_3; lean_object* x_4; lean_object* x_5; 
x_3 = lean_get_stdout();
x_4 = lean_ctor_get(x_3, 4);
lean_inc_ref(x_4);
lean_dec_ref(x_3);
x_5 = lean_apply_2(x_4, x_1, lean_box(0));
return x_5;
}
}
LEAN_EXPORT lean_object* lp_sdf_IO_print___at___00IO_println___at___00loop_spec__0_spec__0___boxed(lean_object* x_1, lean_object* x_2) {
_start:
{
lean_object* x_3; 
x_3 = lp_sdf_IO_print___at___00IO_println___at___00loop_spec__0_spec__0(x_1);
return x_3;
}
}
LEAN_EXPORT lean_object* lp_sdf_IO_println___at___00loop_spec__0(lean_object* x_1) {
_start:
{
uint32_t x_3; lean_object* x_4; lean_object* x_5; 
x_3 = 10;
x_4 = lean_string_push(x_1, x_3);
x_5 = lp_sdf_IO_print___at___00IO_println___at___00loop_spec__0_spec__0(x_4);
return x_5;
}
}
LEAN_EXPORT lean_object* lp_sdf_IO_println___at___00loop_spec__0___boxed(lean_object* x_1, lean_object* x_2) {
_start:
{
lean_object* x_3; 
x_3 = lp_sdf_IO_println___at___00loop_spec__0(x_1);
return x_3;
}
}
static lean_object* _init_lp_sdf_loop___boxed__const__1(void) {
_start:
{
uint32_t x_1; lean_object* x_2; 
x_1 = 1;
x_2 = lean_box_uint32(x_1);
return x_2;
}
}
static lean_object* _init_lp_sdf_loop___boxed__const__2(void) {
_start:
{
uint32_t x_1; lean_object* x_2; 
x_1 = 0;
x_2 = lean_box_uint32(x_1);
return x_2;
}
}
LEAN_EXPORT lean_object* lp_sdf_loop(lean_object* x_1, lean_object* x_2, lean_object* x_3) {
_start:
{
lean_object* x_5; lean_object* x_6; 
x_5 = lean_ctor_get(x_1, 3);
lean_inc_ref(x_5);
x_6 = lean_apply_1(x_5, lean_box(0));
if (lean_obj_tag(x_6) == 0)
{
lean_object* x_7; lean_object* x_8; lean_object* x_9; uint8_t x_10; 
x_7 = lean_ctor_get(x_6, 0);
lean_inc(x_7);
lean_dec_ref(x_6);
x_8 = lean_string_utf8_byte_size(x_7);
x_9 = lean_unsigned_to_nat(0u);
x_10 = lean_nat_dec_eq(x_8, x_9);
if (x_10 == 0)
{
lean_object* x_11; lean_object* x_12; lean_object* x_13; lean_object* x_14; lean_object* x_15; lean_object* x_46; uint8_t x_47; 
lean_inc(x_7);
x_11 = lean_alloc_ctor(0, 3, 0);
lean_ctor_set(x_11, 0, x_7);
lean_ctor_set(x_11, 1, x_9);
lean_ctor_set(x_11, 2, x_8);
x_12 = l___private_Init_Data_String_Slice_0__String_Slice_dropEndWhile_go___at___00String_trimRight_spec__0(x_11, x_8);
lean_dec_ref(x_11);
x_13 = l_String_Slice_toString(x_12);
lean_dec_ref(x_12);
x_14 = lp_sdf_verdict(x_13);
lean_dec_ref(x_13);
x_46 = ((lean_object*)(lp_sdf_verdict___closed__4));
x_47 = lean_string_dec_eq(x_14, x_46);
if (x_47 == 0)
{
goto block_45;
}
else
{
if (x_10 == 0)
{
lean_dec(x_7);
x_15 = lean_box(0);
goto block_23;
}
else
{
goto block_45;
}
}
block_23:
{
lean_object* x_16; lean_object* x_17; lean_object* x_18; uint8_t x_19; 
x_16 = lean_unsigned_to_nat(1u);
x_17 = lean_nat_add(x_2, x_16);
lean_dec(x_2);
x_18 = ((lean_object*)(lp_sdf_verdict___closed__4));
x_19 = lean_string_dec_eq(x_14, x_18);
lean_dec_ref(x_14);
if (x_19 == 0)
{
lean_object* x_20; 
x_20 = lean_nat_add(x_3, x_16);
lean_dec(x_3);
x_2 = x_17;
x_3 = x_20;
goto _start;
}
else
{
x_2 = x_17;
goto _start;
}
}
block_45:
{
lean_object* x_24; uint8_t x_25; 
x_24 = lean_unsigned_to_nat(5u);
x_25 = lean_nat_dec_lt(x_3, x_24);
if (x_25 == 0)
{
lean_dec(x_7);
x_15 = lean_box(0);
goto block_23;
}
else
{
lean_object* x_26; lean_object* x_27; lean_object* x_28; lean_object* x_29; lean_object* x_30; lean_object* x_31; lean_object* x_32; lean_object* x_33; lean_object* x_34; lean_object* x_35; lean_object* x_36; lean_object* x_37; lean_object* x_38; lean_object* x_39; lean_object* x_40; lean_object* x_41; 
x_26 = ((lean_object*)(lp_sdf_split___closed__0));
x_27 = ((lean_object*)(lp_sdf_loop___closed__0));
x_28 = lean_box(0);
x_29 = l_String_splitOnAux(x_14, x_27, x_9, x_9, x_9, x_28);
x_30 = l_List_head_x21___redArg(x_26, x_29);
lean_dec(x_29);
x_31 = ((lean_object*)(lp_sdf_loop___closed__1));
x_32 = lean_string_append(x_30, x_31);
lean_inc(x_2);
x_33 = l_Nat_reprFast(x_2);
x_34 = lean_string_append(x_32, x_33);
lean_dec_ref(x_33);
x_35 = ((lean_object*)(lp_sdf_loop___closed__2));
x_36 = lean_string_append(x_34, x_35);
x_37 = lean_string_append(x_36, x_14);
x_38 = ((lean_object*)(lp_sdf_loop___closed__3));
x_39 = lean_string_append(x_37, x_38);
x_40 = lean_string_append(x_39, x_7);
lean_dec(x_7);
x_41 = lp_sdf_IO_println___at___00loop_spec__0(x_40);
if (lean_obj_tag(x_41) == 0)
{
lean_dec_ref(x_41);
x_15 = lean_box(0);
goto block_23;
}
else
{
uint8_t x_42; 
lean_dec_ref(x_14);
lean_dec(x_3);
lean_dec(x_2);
lean_dec_ref(x_1);
x_42 = !lean_is_exclusive(x_41);
if (x_42 == 0)
{
return x_41;
}
else
{
lean_object* x_43; lean_object* x_44; 
x_43 = lean_ctor_get(x_41, 0);
lean_inc(x_43);
lean_dec(x_41);
x_44 = lean_alloc_ctor(1, 1, 0);
lean_ctor_set(x_44, 0, x_43);
return x_44;
}
}
}
}
}
else
{
lean_object* x_48; lean_object* x_49; lean_object* x_50; lean_object* x_51; lean_object* x_52; lean_object* x_53; lean_object* x_54; lean_object* x_55; lean_object* x_56; lean_object* x_57; 
lean_dec(x_7);
lean_dec_ref(x_1);
x_48 = ((lean_object*)(lp_sdf_loop___closed__4));
lean_inc(x_2);
x_49 = l_Nat_reprFast(x_2);
x_50 = lean_string_append(x_48, x_49);
lean_dec_ref(x_49);
x_51 = ((lean_object*)(lp_sdf_loop___closed__5));
x_52 = lean_string_append(x_50, x_51);
lean_inc(x_3);
x_53 = l_Nat_reprFast(x_3);
x_54 = lean_string_append(x_52, x_53);
lean_dec_ref(x_53);
x_55 = ((lean_object*)(lp_sdf_loop___closed__6));
x_56 = lean_string_append(x_54, x_55);
x_57 = lp_sdf_IO_println___at___00loop_spec__0(x_56);
if (lean_obj_tag(x_57) == 0)
{
lean_object* x_58; uint8_t x_59; uint8_t x_65; 
if (lean_is_exclusive(x_57)) {
 lean_ctor_release(x_57, 0);
 x_58 = x_57;
} else {
 lean_dec_ref(x_57);
 x_58 = lean_box(0);
}
x_65 = lean_nat_dec_eq(x_3, x_9);
lean_dec(x_3);
if (x_65 == 0)
{
lean_dec(x_2);
x_59 = x_65;
goto block_64;
}
else
{
uint8_t x_66; 
x_66 = lean_nat_dec_lt(x_9, x_2);
lean_dec(x_2);
x_59 = x_66;
goto block_64;
}
block_64:
{
if (x_59 == 0)
{
lean_object* x_60; lean_object* x_61; 
x_60 = lp_sdf_loop___boxed__const__1;
if (lean_is_scalar(x_58)) {
 x_61 = lean_alloc_ctor(0, 1, 0);
} else {
 x_61 = x_58;
}
lean_ctor_set(x_61, 0, x_60);
return x_61;
}
else
{
lean_object* x_62; lean_object* x_63; 
x_62 = lp_sdf_loop___boxed__const__2;
if (lean_is_scalar(x_58)) {
 x_63 = lean_alloc_ctor(0, 1, 0);
} else {
 x_63 = x_58;
}
lean_ctor_set(x_63, 0, x_62);
return x_63;
}
}
}
else
{
uint8_t x_67; 
lean_dec(x_3);
lean_dec(x_2);
x_67 = !lean_is_exclusive(x_57);
if (x_67 == 0)
{
return x_57;
}
else
{
lean_object* x_68; lean_object* x_69; 
x_68 = lean_ctor_get(x_57, 0);
lean_inc(x_68);
lean_dec(x_57);
x_69 = lean_alloc_ctor(1, 1, 0);
lean_ctor_set(x_69, 0, x_68);
return x_69;
}
}
}
}
else
{
uint8_t x_70; 
lean_dec(x_3);
lean_dec(x_2);
lean_dec_ref(x_1);
x_70 = !lean_is_exclusive(x_6);
if (x_70 == 0)
{
return x_6;
}
else
{
lean_object* x_71; lean_object* x_72; 
x_71 = lean_ctor_get(x_6, 0);
lean_inc(x_71);
lean_dec(x_6);
x_72 = lean_alloc_ctor(1, 1, 0);
lean_ctor_set(x_72, 0, x_71);
return x_72;
}
}
}
}
LEAN_EXPORT lean_object* lp_sdf_loop___boxed(lean_object* x_1, lean_object* x_2, lean_object* x_3, lean_object* x_4) {
_start:
{
lean_object* x_5; 
x_5 = lp_sdf_loop(x_1, x_2, x_3);
return x_5;
}
}
LEAN_EXPORT lean_object* _lean_main() {
_start:
{
lean_object* x_2; lean_object* x_3; lean_object* x_4; 
x_2 = lean_get_stdin();
x_3 = lean_unsigned_to_nat(0u);
x_4 = lp_sdf_loop(x_2, x_3, x_3);
return x_4;
}
}
LEAN_EXPORT lean_object* lp_sdf_main___boxed(lean_object* x_1) {
_start:
{
lean_object* x_2; 
x_2 = _lean_main();
return x_2;
}
}
lean_object* initialize_Init(uint8_t builtin);
lean_object* initialize_sdf_Sdf(uint8_t builtin);
static bool _G_initialized = false;
LEAN_EXPORT lean_object* initialize_sdf_Main(uint8_t builtin) {
lean_object * res;
if (_G_initialized) return lean_io_result_mk_ok(lean_box(0));
_G_initialized = true;
res = initialize_Init(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
res = initialize_sdf_Sdf(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
lp_sdf_loop___boxed__const__1 = _init_lp_sdf_loop___boxed__const__1();
lean_mark_persistent(lp_sdf_loop___boxed__const__1);
lp_sdf_loop___boxed__const__2 = _init_lp_sdf_loop___boxed__const__2();
lean_mark_persistent(lp_sdf_loop___boxed__const__2);
return lean_io_result_mk_ok(lean_box(0));
}
char ** lean_setup_args(int argc, char ** argv);
void lean_initialize_runtime_module();

  #if defined(WIN32) || defined(_WIN32)
  #include <windows.h>
  #endif

  int main(int argc, char ** argv) {
  #if defined(WIN32) || defined(_WIN32)
  SetErrorMode(SEM_FAILCRITICALERRORS);
  SetConsoleOutputCP(CP_UTF8);
  #endif
  lean_object* in; lean_object* res;
argv = lean_setup_args(argc, argv);
lean_initialize_runtime_module();
lean_set_panic_messages(false);
res = initialize_sdf_Main(1 /* builtin */);
lean_set_panic_messages(true);
lean_io_mark_end_initialization();
if (lean_io_result_is_ok(res)) {
lean_dec_ref(res);
lean_init_task_manager();
res = _lean_main();
}
lean_finalize_task_manager();
if (lean_io_result_is_ok(res)) {
  int ret = lean_unbox_uint32(lean_io_result_get_value(res));
  lean_dec_ref(res);
  return ret;
} else {
  lean_io_result_show_error(res);
  lean_dec_ref(res);
  return 1;
}
}
#ifdef __cplusplus
}
#endif
