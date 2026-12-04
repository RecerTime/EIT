
#ifndef __BSP_H
#define __BSP_H

#include "main.h"
#include "crc.h"
#include "gpio.h"

void HAL_usDelay(uint16_t us);

typedef struct{
	
	UART_HandleTypeDef *uart;
	
	GPIO_TypeDef *dir_port;
	uint16_t dir_pin;
	
	uint8_t rxbuf[32];//no need initation
	uint8_t txbuf[32];//no need initation
	uint8_t rxcnt;
	uint8_t txcnt;
	
}rs485_t;

typedef struct{

	GPIO_TypeDef *add1_port, *add2_port, *add3_port;
	uint16_t add1_pin, add2_pin, add3_pin;

	rs485_t *rs485;//heritate from rs485
	uint8_t add,add_rec;
	uint8_t fun;
	uint16_t reg_add,reg_cnt;
	uint8_t byte_cnt;
	uint8_t *reg_data;
	uint16_t crc_rec,crc_calc;

}modbus_t;

void rs485_init(rs485_t *obj);
void rs485_txen(rs485_t *obj);
void rs485_rxen(rs485_t *obj);

extern modbus_t modbus1;//announcement; not give initial value
void modbus_init(modbus_t *obj);
HAL_StatusTypeDef modbus_handle(modbus_t *obj);
//    address initialization
uint8_t modbus_address_init(modbus_t *obj);

typedef struct{

    // IO assignment
    GPIO_TypeDef *rstport, *datport, *clkport, *stbport;
    uint16_t rstpin, datpin, clkpin, stbpin;

} ch446q_t;

void ch446q_init(ch446q_t *ch);
void ch446q_reset(ch446q_t *ch);
void ch446q_send_op(ch446q_t *ch, uint8_t x, uint8_t y, uint8_t state);

extern ch446q_t ch446q;


#endif /* __BSP_H */
