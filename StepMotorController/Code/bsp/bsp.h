#ifndef BSP_H
#define BSP_H

#include "main.h"
#include "gpio.h"
#include "crc.h"

typedef struct {
    // hardware definitions
    GPIO_TypeDef *p1_port,*p2_port,*p3_port,*p4_port;
    uint16_t p1_pin,p2_pin,p3_pin,p4_pin;

    uint16_t target_pos,cur_pos;
    uint16_t step_time;
    uint32_t last_step_time,next_step_time;
    enum {busy, idle} state;
    enum {U, AB, BC, CD, DA} step_state;
} step;

extern step step1, step2;

void step_init(step *step);

void step_setpos(step *step, uint16_t target_pos);

void step_setspeed(step *step, uint16_t target_speed);

void step_handle(step *step);

typedef struct{
	
	UART_HandleTypeDef *uart;
	
	GPIO_TypeDef *dir_port;
	uint16_t dir_pin;
	
	uint8_t rxbuf[32];//no need initation
	uint8_t txbuf[32];//no need initation
	uint8_t rxcnt;
	uint8_t txcnt;
	
}rs485_t;

void rs485_init(rs485_t *obj);
void rs485_txen(rs485_t *obj);
void rs485_rxen(rs485_t *obj);

typedef struct{
	
	rs485_t *rs485;//heritate from rs485
	uint8_t add,add_rec;
	uint8_t fun;
	uint16_t reg_add,reg_cnt;
	uint8_t byte_cnt;
	uint8_t *reg_data;
	uint16_t crc_rec,crc_calc;

}modbus_t;

extern modbus_t modbus1;//announcement; not give initial value

void modbus_init(modbus_t *obj);

HAL_StatusTypeDef modbus_handle(modbus_t *obj);



#endif // BSP_H